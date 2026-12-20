#!/usr/bin/env python3
"""Part 5.2 - zero-shot vs few-shot relation extraction with OpenRouter.

The script reads the shared system prompt, the two user-prompt templates, the
few-shot examples and the JSON schema, then calls OpenRouter.  It saves the
rendered prompts, raw responses, parsed JSON, a long relation table and basic
validation results.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import time
from datetime import datetime, timezone
from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_ABSTRACT = ROOT / "data" / "part5" / "pubmed_abstract.txt"
DEFAULT_LLM_DIR = ROOT / "data" / "part5" / "llm"
DEFAULT_PROMPT_DIR = DEFAULT_LLM_DIR / "prompts"
DEFAULT_OUT_DIR = DEFAULT_LLM_DIR / "outputs"
DEFAULT_SCHEMA = DEFAULT_LLM_DIR / "schema.json"
DEFAULT_EXAMPLES = DEFAULT_LLM_DIR / "few_shot_examples.json"
API_URL = "https://openrouter.ai/api/v1/chat/completions"

ALLOWED_TYPES = {"Disease", "Gene", "Protein"}
ALLOWED_PREDICATES = {
    "risk_factor_for",
    "accumulates_in",
    "pathology_in",
    "associated_with",
}
ALLOWED_CONFIDENCE = {"high", "medium", "low"}


def load_env_file(path: Path, *, override: bool = False) -> None:
    """Load KEY=VALUE pairs from a .env file without extra dependencies.

    Existing environment variables win by default, so exporting the key in the
    shell still takes precedence over the file.
    """
    if not path.exists():
        return
    for raw_line in path.read_text(encoding="utf-8").splitlines():
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        if line.startswith("export "):
            line = line[len("export ") :].strip()
        if "=" not in line:
            continue
        key, value = line.split("=", 1)
        key = key.strip()
        value = value.strip()
        if len(value) >= 2 and value[0] == value[-1] and value[0] in {"'", '"'}:
            value = value[1:-1]
        if not key:
            continue
        if override:
            os.environ[key] = value
        else:
            os.environ.setdefault(key, value)


def read_text(path: Path) -> str:
    return path.read_text(encoding="utf-8").strip()


def write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def write_json(path: Path, value) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(value, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )


def render_template(template: str, **values: str) -> str:
    rendered = template
    for key, value in values.items():
        rendered = rendered.replace("{{" + key + "}}", value)
    return rendered


def format_examples(examples: list[dict]) -> str:
    blocks: list[str] = []
    for index, example in enumerate(examples, start=1):
        text = json.dumps(example["text"], ensure_ascii=False)
        output = json.dumps(example["output"], indent=2, ensure_ascii=False)
        blocks.append(f"Example {index}\nText: {text}\nOutput:\n{output}")
    return "\n\n".join(blocks)


def build_prompts(
    abstract: str,
    templates: dict[str, str],
    examples: list[dict],
) -> dict[str, str]:
    return {
        "zero_shot": render_template(
            templates["zero_shot"],
            ABSTRACT=abstract,
        ),
        "few_shot": render_template(
            templates["few_shot"],
            ABSTRACT=abstract,
            EXAMPLES=format_examples(examples),
        ),
    }


def extract_message_content(response_data: dict) -> str:
    choices = response_data.get("choices") or []
    if not choices:
        raise RuntimeError("OpenRouter returned no choices.")
    message = choices[0].get("message") or {}
    content = message.get("content")
    if isinstance(content, list):
        content = "".join(
            part.get("text", "")
            for part in content
            if isinstance(part, dict)
        )
    if not isinstance(content, str) or not content.strip():
        raise RuntimeError("OpenRouter returned an empty message.")
    return content


def call_openrouter(
    *,
    system_prompt: str,
    user_prompt: str,
    model: str,
    top_p: float,
    seed: int | None,
    max_tokens: int,
    json_mode: str,
    response_format: dict,
    timeout: int,
) -> tuple[str, dict]:
    api_key = os.environ.get("OPENROUTER_API_KEY")
    if not api_key:
        raise RuntimeError(
            "OPENROUTER_API_KEY is not set. Put it in .env, pass --env-file, "
            'or export it, e.g. export OPENROUTER_API_KEY="sk-or-..."'
        )

    # Mistral 5 Flash does not list temperature as a supported parameter on
    # OpenRouter, so leave temperature at the provider default.
    payload: dict = {
        "model": model,
        "messages": [
            {"role": "system", "content": system_prompt},
            {"role": "user", "content": user_prompt},
        ],
        "max_tokens": max_tokens,
        "top_p": top_p,
    }
    if seed is not None:
        payload["seed"] = seed
    if json_mode == "schema":
        payload["response_format"] = response_format
    elif json_mode == "object":
        payload["response_format"] = {"type": "json_object"}

    response = requests.post(
        API_URL,
        headers={
            "Authorization": f"Bearer {api_key}",
            "Content-Type": "application/json",
        },
        json=payload,
        timeout=timeout,
    )
    if not response.ok:
        raise RuntimeError(
            f"OpenRouter error {response.status_code}: {response.text[:1000]}"
        )

    data = response.json()
    return extract_message_content(data), data


def strip_code_fences(text: str) -> str:
    text = text.strip()
    if text.startswith("```"):
        text = re.sub(r"^```(?:json)?\s*", "", text)
        text = re.sub(r"\s*```$", "", text)
    return text.strip()


def parse_json_content(content: str) -> dict:
    text = strip_code_fences(content)
    try:
        return json.loads(text)
    except json.JSONDecodeError:
        start = text.find("{")
        end = text.rfind("}")
        if start >= 0 and end > start:
            return json.loads(text[start : end + 1])
        raise


def validate_payload(payload: dict, abstract: str) -> list[str]:
    issues: list[str] = []
    if not isinstance(payload, dict):
        return ["top-level JSON is not an object"]

    entities = payload.get("entities")
    relationships = payload.get("relationships")
    if not isinstance(entities, list):
        issues.append('"entities" is missing or not a list')
        entities = []
    if not isinstance(relationships, list):
        issues.append('"relationships" is missing or not a list')
        relationships = []

    entity_by_id: dict[str, dict] = {}
    for index, entity in enumerate(entities):
        label = f"entity[{index}]"
        if not isinstance(entity, dict):
            issues.append(f"{label} is not an object")
            continue
        for key in ("id", "text", "type"):
            if key not in entity or not isinstance(entity[key], str) or not entity[key]:
                issues.append(f"{label} has missing/empty {key!r}")
        entity_id = entity.get("id")
        if isinstance(entity_id, str):
            if entity_id in entity_by_id:
                issues.append(f"duplicate entity id {entity_id!r}")
            entity_by_id[entity_id] = entity
        if entity.get("type") not in ALLOWED_TYPES:
            issues.append(
                f"{label} has type {entity.get('type')!r}; "
                f"allowed: {sorted(ALLOWED_TYPES)}"
            )

    for index, relation in enumerate(relationships):
        label = f"relationship[{index}]"
        if not isinstance(relation, dict):
            issues.append(f"{label} is not an object")
            continue
        for key in ("subject", "predicate", "object", "evidence", "confidence"):
            if key not in relation or not isinstance(relation[key], str):
                issues.append(f"{label} has missing/non-string {key!r}")
        subject = relation.get("subject")
        obj = relation.get("object")
        if subject not in entity_by_id:
            issues.append(f"{label} subject {subject!r} is not a defined entity")
        if obj not in entity_by_id:
            issues.append(f"{label} object {obj!r} is not a defined entity")
        if relation.get("predicate") not in ALLOWED_PREDICATES:
            issues.append(
                f"{label} predicate {relation.get('predicate')!r} is not allowed"
            )
        if relation.get("confidence") not in ALLOWED_CONFIDENCE:
            issues.append(
                f"{label} confidence {relation.get('confidence')!r} is not allowed"
            )
        evidence = relation.get("evidence")
        if isinstance(evidence, str) and evidence not in abstract:
            issues.append(f"{label} evidence is not a verbatim substring")
    return issues


def relation_rows(
    payload: dict,
    *,
    strategy: str,
    run: int,
    abstract: str,
) -> list[dict]:
    entities = {
        entity.get("id"): entity
        for entity in payload.get("entities", [])
        if isinstance(entity, dict) and isinstance(entity.get("id"), str)
    }
    rows: list[dict] = []
    for relation in payload.get("relationships", []):
        if not isinstance(relation, dict):
            continue
        subject = entities.get(relation.get("subject"), {})
        obj = entities.get(relation.get("object"), {})
        evidence = relation.get("evidence", "")
        rows.append(
            {
                "strategy": strategy,
                "run": run,
                "subject_id": relation.get("subject", ""),
                "subject_text": subject.get("text", ""),
                "subject_type": subject.get("type", ""),
                "predicate": relation.get("predicate", ""),
                "object_id": relation.get("object", ""),
                "object_text": obj.get("text", ""),
                "object_type": obj.get("type", ""),
                "evidence": evidence,
                "confidence": relation.get("confidence", ""),
                "evidence_in_abstract": int(
                    isinstance(evidence, str) and evidence in abstract
                ),
            }
        )
    return rows


def write_csv(path: Path, rows: list[dict], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--strategy",
        choices=["zero_shot", "few_shot", "both"],
        default="both",
    )
    parser.add_argument("--runs", type=int, default=3)
    parser.add_argument("--model", default="mistralai/mistral-5-flash")
    parser.add_argument("--top-p", type=float, default=1.0)
    parser.add_argument(
        "--seed",
        type=int,
        default=None,
        help="Optional sampling seed; omit for normal stochastic runs.",
    )
    parser.add_argument("--max-tokens", type=int, default=8000)
    parser.add_argument(
        "--json-mode",
        choices=["schema", "object", "none"],
        default="schema",
        help="How to request JSON from OpenRouter.",
    )
    parser.add_argument("--abstract", type=Path, default=DEFAULT_ABSTRACT)
    parser.add_argument("--prompt-dir", type=Path, default=DEFAULT_PROMPT_DIR)
    parser.add_argument("--schema", type=Path, default=DEFAULT_SCHEMA)
    parser.add_argument("--examples", type=Path, default=DEFAULT_EXAMPLES)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--timeout", type=int, default=120)
    parser.add_argument(
        "--env-file",
        type=Path,
        default=ROOT / ".env",
        help="Optional .env file with OPENROUTER_API_KEY (default: ./.env).",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Render and save the prompts without calling the API.",
    )
    args = parser.parse_args()

    if args.runs < 1:
        raise SystemExit("--runs must be at least 1")
    if not 0 <= args.top_p <= 1:
        raise SystemExit("--top-p must be between 0 and 1")

    load_env_file(args.env_file)

    abstract = read_text(args.abstract)
    system_prompt = read_text(args.prompt_dir / "system.txt")
    templates = {
        "zero_shot": read_text(args.prompt_dir / "zero_shot.txt"),
        "few_shot": read_text(args.prompt_dir / "few_shot.txt"),
    }
    examples = json.loads(args.examples.read_text(encoding="utf-8"))
    response_format = json.loads(args.schema.read_text(encoding="utf-8"))

    strategies = (
        ["zero_shot", "few_shot"]
        if args.strategy == "both"
        else [args.strategy]
    )
    prompts = build_prompts(abstract, templates, examples)

    args.out_dir.mkdir(parents=True, exist_ok=True)
    prompt_out_dir = args.out_dir / "prompts"
    prompt_out_dir.mkdir(parents=True, exist_ok=True)

    for strategy in strategies:
        preview = (
            "=== SYSTEM ===\n"
            f"{system_prompt}\n\n"
            "=== USER ===\n"
            f"{prompts[strategy]}\n"
        )
        write_text(prompt_out_dir / f"{strategy}.txt", preview)

    if args.dry_run:
        print("Dry run: prompts rendered, no API calls made.")
        for strategy in strategies:
            print(
                f"  {strategy}: {len(prompts[strategy])} user-prompt chars; "
                f"{prompt_out_dir / f'{strategy}.txt'}"
            )
        return

    if not os.environ.get("OPENROUTER_API_KEY"):
        raise SystemExit(
            "OPENROUTER_API_KEY is not set in .env or the environment."
        )

    config = {
        "timestamp": datetime.now(timezone.utc).isoformat(),
        "api_url": API_URL,
        "model": args.model,
        "abstract_file": str(args.abstract),
        "env_file": str(args.env_file),
        "prompt_files": {
            "system": str(args.prompt_dir / "system.txt"),
            "zero_shot": str(args.prompt_dir / "zero_shot.txt"),
            "few_shot": str(args.prompt_dir / "few_shot.txt"),
            "examples": str(args.examples),
            "schema": str(args.schema),
        },
        "parameters": {
            "top_p": args.top_p,
            "seed": args.seed,
            "max_tokens": args.max_tokens,
            "json_mode": args.json_mode,
            "runs": args.runs,
            "temperature": None,
        },
        "runs": [],
    }
    write_json(args.out_dir / "run_config.json", config)

    all_rows: list[dict] = []
    all_issues: list[dict] = []
    run_summary: list[dict] = []

    for strategy in strategies:
        for run in range(1, args.runs + 1):
            print(f"{strategy} run {run}/{args.runs} ...", end=" ", flush=True)
            raw_content = ""
            usage: dict = {}
            finish_reason = ""
            try:
                raw_content, response_data = call_openrouter(
                    system_prompt=system_prompt,
                    user_prompt=prompts[strategy],
                    model=args.model,
                    top_p=args.top_p,
                    seed=args.seed,
                    max_tokens=args.max_tokens,
                    json_mode=args.json_mode,
                    response_format=response_format,
                    timeout=args.timeout,
                )
                usage = response_data.get("usage") or {}
                choices = response_data.get("choices") or []
                finish_reason = (
                    choices[0].get("finish_reason", "") if choices else ""
                )
                write_text(
                    args.out_dir / f"{strategy}_run{run}.raw.txt",
                    raw_content,
                )
                if finish_reason == "length":
                    raise RuntimeError(
                        f"Output truncated at max_tokens={args.max_tokens}; "
                        "increase --max-tokens and rerun."
                    )
                parsed = parse_json_content(raw_content)
                write_json(
                    args.out_dir / f"{strategy}_run{run}.json",
                    parsed,
                )
                issues = validate_payload(parsed, abstract)
                rows = relation_rows(
                    parsed,
                    strategy=strategy,
                    run=run,
                    abstract=abstract,
                )
                all_rows.extend(rows)
                for issue in issues:
                    all_issues.append(
                        {
                            "strategy": strategy,
                            "run": run,
                            "issue": issue,
                        }
                    )
                run_summary.append(
                    {
                        "strategy": strategy,
                        "run": run,
                        "json_valid": 1,
                        "n_entities": len(parsed.get("entities", [])),
                        "n_relationships": len(parsed.get("relationships", [])),
                        "n_issues": len(issues),
                        "finish_reason": finish_reason,
                        "prompt_tokens": usage.get("prompt_tokens", ""),
                        "completion_tokens": usage.get("completion_tokens", ""),
                        "total_tokens": usage.get("total_tokens", ""),
                    }
                )
                print(
                    f"OK ({len(parsed.get('entities', []))} entities, "
                    f"{len(parsed.get('relationships', []))} relations, "
                    f"{len(issues)} issues)"
                )
            except Exception as exc:  # noqa: BLE001 - keep the run reproducible
                if raw_content:
                    write_text(
                        args.out_dir / f"{strategy}_run{run}.raw.txt",
                        raw_content,
                    )
                all_issues.append(
                    {
                        "strategy": strategy,
                        "run": run,
                        "issue": f"{type(exc).__name__}: {exc}",
                    }
                )
                run_summary.append(
                    {
                        "strategy": strategy,
                        "run": run,
                        "json_valid": 0,
                        "n_entities": "",
                        "n_relationships": "",
                        "n_issues": 1,
                        "finish_reason": finish_reason,
                        "prompt_tokens": usage.get("prompt_tokens", ""),
                        "completion_tokens": usage.get("completion_tokens", ""),
                        "total_tokens": usage.get("total_tokens", ""),
                    }
                )
                print(f"FAILED: {exc}")

            config["runs"] = run_summary
            write_json(args.out_dir / "run_config.json", config)
            if run < args.runs:
                time.sleep(1)

    relation_fields = [
        "strategy",
        "run",
        "subject_id",
        "subject_text",
        "subject_type",
        "predicate",
        "object_id",
        "object_text",
        "object_type",
        "evidence",
        "confidence",
        "evidence_in_abstract",
    ]
    write_csv(
        args.out_dir / "relations.csv",
        all_rows,
        relation_fields,
    )
    write_csv(
        args.out_dir / "validation.csv",
        all_issues,
        ["strategy", "run", "issue"],
    )
    write_csv(
        args.out_dir / "run_summary.csv",
        run_summary,
        [
            "strategy",
            "run",
            "json_valid",
            "n_entities",
            "n_relationships",
            "n_issues",
            "finish_reason",
            "prompt_tokens",
            "completion_tokens",
            "total_tokens",
        ],
    )

    print(f"\nWrote {args.out_dir / 'relations.csv'}")
    print(f"Wrote {args.out_dir / 'validation.csv'}")
    print(f"Wrote {args.out_dir / 'run_summary.csv'}")


if __name__ == "__main__":
    main()
