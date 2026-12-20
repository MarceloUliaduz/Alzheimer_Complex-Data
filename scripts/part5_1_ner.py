#!/usr/bin/env python3
"""Part 5.1 - biomedical NER on the AD PubMed abstract.

The script is deliberately split into two stages:

1. conservative preprocessing and raw predictions from the four scispaCy
   pipelines;
2. evaluation against the flat 14-mention gold standard.

All character offsets refer to data/part5/preprocessed/abstract_clean.txt.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import warnings
from collections import Counter
from pathlib import Path

import spacy

warnings.filterwarnings("ignore", category=SyntaxWarning)
warnings.filterwarnings("ignore", message=".*Possible set union.*")

MODELS = {
    "core": "en_core_sci_sm",
    "bc5cdr": "en_ner_bc5cdr_md",
    "bionlp13cg": "en_ner_bionlp13cg_md",
    "jnlpba": "en_ner_jnlpba_md",
}

# Per-model evaluation policy.  A model is scored only on the labels it was
# trained for; its other labels are reported separately as out-of-schema
# output rather than as target false positives.
MODEL_TARGETS = {
    "core": {
        "labels": {"ENTITY"},
        "gold_types": {"Disease", "Gene", "Protein"},
        "type_mode": "none",
        "scoring": "span_only",
    },
    "bc5cdr": {
        "labels": {"DISEASE"},
        "gold_types": {"Disease"},
        "type_mode": "exact",
        "scoring": "type_aware",
    },
    "bionlp13cg": {
        "labels": {"GENE_OR_GENE_PRODUCT"},
        "gold_types": {"Gene", "Protein"},
        "type_mode": "supertype",
        "scoring": "type_aware_supertype",
    },
    "jnlpba": {
        "labels": {"PROTEIN"},
        "gold_types": {"Protein"},
        "type_mode": "exact",
        "scoring": "type_aware",
    },
}

MODEL_LABEL_TO_TYPE = {
    "DISEASE": "Disease",
    "PROTEIN": "Protein",
}

DISABLE_FOR_NER = ["tagger", "attribute_ruler", "lemmatizer", "parser"]


def clean_text(raw: str) -> str:
    """Collapse hard wrapping/extra whitespace without changing the wording.

    Case, punctuation, Greek letters, and hyphens are preserved.  All
    character offsets in the outputs refer to this cleaned string.
    """
    return re.sub(r"\s+", " ", raw).strip()


def load_pipeline(model_name: str, *, keep_parser: bool = False):
    disable = [] if keep_parser else DISABLE_FOR_NER
    return spacy.load(model_name, disable=disable)


def sentence_id_for(start: int, sentences) -> int:
    for sent_id, sent in enumerate(sentences):
        if sent.start_char <= start < sent.end_char:
            return sent_id
    return -1


def write_sentences(path: Path, sentences) -> None:
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=["sent_id", "start", "end", "n_tokens", "text"],
        )
        writer.writeheader()
        for sent_id, sent in enumerate(sentences):
            writer.writerow(
                {
                    "sent_id": sent_id,
                    "start": sent.start_char,
                    "end": sent.end_char,
                    "n_tokens": len(sent),
                    "text": sent.text,
                }
            )


def write_tokens(path: Path, doc) -> None:
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=[
                "sent_id",
                "token_id",
                "text",
                "start",
                "end",
                "pos",
                "lemma",
                "is_punct",
                "like_num",
            ],
        )
        writer.writeheader()
        for sent_id, sent in enumerate(doc.sents):
            for token_id, token in enumerate(sent):
                writer.writerow(
                    {
                        "sent_id": sent_id,
                        "token_id": token_id,
                        "text": token.text,
                        "start": token.idx,
                        "end": token.idx + len(token.text),
                        "pos": token.pos_,
                        "lemma": token.lemma_,
                        "is_punct": int(token.is_punct),
                        "like_num": int(token.like_num),
                    }
                )


def collect_predictions(text: str, model_keys: list[str], core_doc) -> list[dict]:
    sentences = list(core_doc.sents)

    rows: list[dict] = []
    for key in model_keys:
        if key == "core":
            doc = core_doc
        else:
            nlp = load_pipeline(MODELS[key])
            doc = nlp(text)

        seen: set[tuple[int, int, str]] = set()
        for ent in doc.ents:
            signature = (ent.start_char, ent.end_char, ent.label_)
            if signature in seen:
                continue
            seen.add(signature)
            rows.append(
                {
                    "model": key,
                    "model_name": MODELS[key],
                    "sent_id": sentence_id_for(ent.start_char, sentences),
                    "start": ent.start_char,
                    "end": ent.end_char,
                    "text": ent.text,
                    "label": ent.label_,
                }
            )

    rows.sort(key=lambda row: (row["start"], row["end"], row["model"]))
    return rows


def write_predictions(path: Path, rows: list[dict]) -> None:
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=[
                "model",
                "model_name",
                "sent_id",
                "start",
                "end",
                "text",
                "label",
            ],
        )
        writer.writeheader()
        writer.writerows(rows)


def load_gold(path: Path) -> list[dict]:
    with path.open(newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    for row in rows:
        row["gold_id"] = int(row["gold_id"])
        row["sent_id"] = int(row["sent_id"])
        row["start"] = int(row["start"])
        row["end"] = int(row["end"])
    return rows


def type_compatible(pred_label: str, gold_type: str, spec: dict) -> bool:
    mode = spec["type_mode"]
    if mode == "none":
        return True
    if mode == "exact":
        return MODEL_LABEL_TO_TYPE.get(pred_label) == gold_type
    if mode == "supertype":
        return pred_label == "GENE_OR_GENE_PRODUCT" and gold_type in {"Gene", "Protein"}
    return False


def greedy_match(
    predictions: list[dict],
    gold: list[dict],
    spec: dict,
    *,
    exact: bool,
) -> tuple[list[tuple[int, int]], set[int], set[int]]:
    """One-to-one greedy matching; exact spans are preferred over overlaps."""
    candidates: list[tuple[int, int, int, int]] = []
    for pred_idx, pred in enumerate(predictions):
        for gold_idx, item in enumerate(gold):
            if not type_compatible(pred["label"], item["type"], spec):
                continue
            if exact:
                if pred["start"] == item["start"] and pred["end"] == item["end"]:
                    candidates.append((0, 0, pred_idx, gold_idx))
            else:
                overlaps = max(pred["start"], item["start"]) < min(
                    pred["end"], item["end"]
                )
                if overlaps:
                    exact_span = int(
                        pred["start"] == item["start"]
                        and pred["end"] == item["end"]
                    )
                    distance = abs(pred["start"] - item["start"]) + abs(
                        pred["end"] - item["end"]
                    )
                    candidates.append(
                        (0 if exact_span else 1, distance, pred_idx, gold_idx)
                    )

    candidates.sort()
    pairs: list[tuple[int, int]] = []
    used_predictions: set[int] = set()
    used_gold: set[int] = set()
    for _, _, pred_idx, gold_idx in candidates:
        if pred_idx in used_predictions or gold_idx in used_gold:
            continue
        used_predictions.add(pred_idx)
        used_gold.add(gold_idx)
        pairs.append((pred_idx, gold_idx))

    return pairs, used_predictions, used_gold


def prf(tp: int, fp: int, fn: int) -> tuple[float, float, float]:
    precision = tp / (tp + fp) if tp + fp else 0.0
    recall = tp / (tp + fn) if tp + fn else 0.0
    f1 = 2 * precision * recall / (precision + recall) if precision + recall else 0.0
    return precision, recall, f1


def overlaps_any(pred: dict, gold: list[dict]) -> list[dict]:
    return [
        item
        for item in gold
        if max(pred["start"], item["start"]) < min(pred["end"], item["end"])
    ]


def evaluate_model(model: str, predictions: list[dict], gold: list[dict]) -> tuple[dict, list[dict], list[dict]]:
    spec = MODEL_TARGETS[model]
    scored = [pred for pred in predictions if pred["label"] in spec["labels"]]
    other = [pred for pred in predictions if pred["label"] not in spec["labels"]]
    gold_subset = [item for item in gold if item["type"] in spec["gold_types"]]

    exact_pairs, exact_used_p, exact_used_g = greedy_match(
        scored, gold_subset, spec, exact=True
    )
    relaxed_pairs, relaxed_used_p, relaxed_used_g = greedy_match(
        scored, gold_subset, spec, exact=False
    )

    tp_exact = len(exact_pairs)
    fp_exact = len(scored) - tp_exact
    fn_exact = len(gold_subset) - tp_exact
    tp_relaxed = len(relaxed_pairs)
    fp_relaxed = len(scored) - tp_relaxed
    fn_relaxed = len(gold_subset) - tp_relaxed

    p_exact, r_exact, f_exact = prf(tp_exact, fp_exact, fn_exact)
    p_relaxed, r_relaxed, f_relaxed = prf(tp_relaxed, fp_relaxed, fn_relaxed)

    summary = {
        "model": model,
        "model_name": MODELS[model],
        "scoring": spec["scoring"],
        "scored_labels": "|".join(sorted(spec["labels"])),
        "gold_types": "|".join(sorted(spec["gold_types"])),
        "n_gold": len(gold_subset),
        "n_scored_predictions": len(scored),
        "n_out_of_schema": len(other),
        "tp_exact": tp_exact,
        "fp_exact": fp_exact,
        "fn_exact": fn_exact,
        "precision_exact": p_exact,
        "recall_exact": r_exact,
        "f1_exact": f_exact,
        "tp_relaxed": tp_relaxed,
        "fp_relaxed": fp_relaxed,
        "fn_relaxed": fn_relaxed,
        "precision_relaxed": p_relaxed,
        "recall_relaxed": r_relaxed,
        "f1_relaxed": f_relaxed,
    }

    match_rows: list[dict] = []
    for mode, pairs, used_p, used_g in [
        ("exact", exact_pairs, exact_used_p, exact_used_g),
        ("relaxed", relaxed_pairs, relaxed_used_p, relaxed_used_g),
    ]:
        pred_to_gold = {pred_idx: gold_idx for pred_idx, gold_idx in pairs}
        for gold_idx, item in enumerate(gold_subset):
            if gold_idx in used_g:
                pred_idx = next(
                    pred_idx
                    for pred_idx, matched_gold_idx in pred_to_gold.items()
                    if matched_gold_idx == gold_idx
                )
                pred = scored[pred_idx]
                relation = (
                    "exact"
                    if pred["start"] == item["start"] and pred["end"] == item["end"]
                    else "partial"
                )
                match_rows.append(
                    {
                        "model": model,
                        "mode": mode,
                        "status": "TP",
                        "gold_id": item["gold_id"],
                        "gold_text": item["text"],
                        "gold_type": item["type"],
                        "gold_identifier": item["identifier"],
                        "pred_text": pred["text"],
                        "pred_label": pred["label"],
                        "gold_start": item["start"],
                        "gold_end": item["end"],
                        "pred_start": pred["start"],
                        "pred_end": pred["end"],
                        "span_relation": relation,
                        "note": item.get("notes", ""),
                    }
                )
            else:
                if mode == "exact":
                    note = (
                        "partial/boundary"
                        if gold_idx in relaxed_used_g
                        else "missed"
                    )
                else:
                    note = "missed"
                match_rows.append(
                    {
                        "model": model,
                        "mode": mode,
                        "status": "FN",
                        "gold_id": item["gold_id"],
                        "gold_text": item["text"],
                        "gold_type": item["type"],
                        "gold_identifier": item["identifier"],
                        "pred_text": "",
                        "pred_label": "",
                        "gold_start": item["start"],
                        "gold_end": item["end"],
                        "pred_start": "",
                        "pred_end": "",
                        "span_relation": "none",
                        "note": note,
                    }
                )

        for pred_idx, pred in enumerate(scored):
            if pred_idx in used_p:
                continue
            if mode == "exact":
                note = (
                    "partial/boundary"
                    if overlaps_any(pred, gold_subset)
                    else "spurious"
                )
            else:
                note = "spurious"
            match_rows.append(
                {
                    "model": model,
                    "mode": mode,
                    "status": "FP",
                    "gold_id": "",
                    "gold_text": "",
                    "gold_type": "",
                    "gold_identifier": "",
                    "pred_text": pred["text"],
                    "pred_label": pred["label"],
                    "gold_start": "",
                    "gold_end": "",
                    "pred_start": pred["start"],
                    "pred_end": pred["end"],
                    "span_relation": "none",
                    "note": note,
                }
            )

    out_of_schema_rows: list[dict] = []
    for pred in other:
        overlapping = overlaps_any(pred, gold)
        out_of_schema_rows.append(
            {
                "model": model,
                "text": pred["text"],
                "label": pred["label"],
                "sent_id": pred["sent_id"],
                "start": pred["start"],
                "end": pred["end"],
                "overlaps_gold_ids": "|".join(
                    str(item["gold_id"]) for item in overlapping
                ),
                "overlaps_gold_types": "|".join(
                    item["type"] for item in overlapping
                ),
                "overlaps_gold_text": "|".join(
                    item["text"] for item in overlapping
                ),
                "overlaps_gold_identifiers": "|".join(
                    item["identifier"] for item in overlapping
                ),
                "note": (
                    "overlaps gold but label is outside the target schema"
                    if overlapping
                    else "no gold overlap"
                ),
            }
        )

    return summary, match_rows, out_of_schema_rows


def write_evaluation(
    out_dir: Path,
    summaries: list[dict],
    matches: list[dict],
    out_of_schema: list[dict],
) -> None:
    summary_fields = [
        "model",
        "model_name",
        "scoring",
        "scored_labels",
        "gold_types",
        "n_gold",
        "n_scored_predictions",
        "n_out_of_schema",
        "tp_exact",
        "fp_exact",
        "fn_exact",
        "precision_exact",
        "recall_exact",
        "f1_exact",
        "tp_relaxed",
        "fp_relaxed",
        "fn_relaxed",
        "precision_relaxed",
        "recall_relaxed",
        "f1_relaxed",
    ]
    with (out_dir / "ner_evaluation_summary.csv").open(
        "w", newline="", encoding="utf-8"
    ) as fh:
        writer = csv.DictWriter(fh, fieldnames=summary_fields)
        writer.writeheader()
        writer.writerows(summaries)

    (out_dir / "ner_evaluation_summary.json").write_text(
        json.dumps(summaries, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )

    match_fields = [
        "model",
        "mode",
        "status",
        "gold_id",
        "gold_text",
        "gold_type",
        "gold_identifier",
        "pred_text",
        "pred_label",
        "gold_start",
        "gold_end",
        "pred_start",
        "pred_end",
        "span_relation",
        "note",
    ]
    with (out_dir / "ner_evaluation_matches.csv").open(
        "w", newline="", encoding="utf-8"
    ) as fh:
        writer = csv.DictWriter(fh, fieldnames=match_fields)
        writer.writeheader()
        writer.writerows(matches)

    out_fields = [
        "model",
        "text",
        "label",
        "sent_id",
        "start",
        "end",
        "overlaps_gold_ids",
        "overlaps_gold_types",
        "overlaps_gold_text",
        "overlaps_gold_identifiers",
        "note",
    ]
    with (out_dir / "ner_out_of_schema.csv").open(
        "w", newline="", encoding="utf-8"
    ) as fh:
        writer = csv.DictWriter(fh, fieldnames=out_fields)
        writer.writeheader()
        writer.writerows(out_of_schema)

    error_rows: list[dict] = []
    for row in matches:
        if row["mode"] != "relaxed":
            continue
        if row["status"] == "FN":
            error_rows.append(
                {
                    "model": row["model"],
                    "error_type": "missed",
                    "text": row["gold_text"],
                    "label": row["gold_type"],
                    "start": row["gold_start"],
                    "end": row["gold_end"],
                    "gold_id": row["gold_id"],
                    "gold_text": row["gold_text"],
                    "gold_type": row["gold_type"],
                    "gold_identifier": row["gold_identifier"],
                    "details": row["note"],
                }
            )
        elif row["status"] == "TP" and row["span_relation"] == "partial":
            error_rows.append(
                {
                    "model": row["model"],
                    "error_type": "partial_or_boundary",
                    "text": row["pred_text"],
                    "label": row["pred_label"],
                    "start": row["pred_start"],
                    "end": row["pred_end"],
                    "gold_id": row["gold_id"],
                    "gold_text": row["gold_text"],
                    "gold_type": row["gold_type"],
                    "gold_identifier": row["gold_identifier"],
                    "details": "overlaps but does not exactly match the gold span",
                }
            )
        elif row["status"] == "FP":
            error_rows.append(
                {
                    "model": row["model"],
                    "error_type": "spurious",
                    "text": row["pred_text"],
                    "label": row["pred_label"],
                    "start": row["pred_start"],
                    "end": row["pred_end"],
                    "gold_id": "",
                    "gold_text": "",
                    "gold_type": "",
                    "gold_identifier": "",
                    "details": row["note"],
                }
            )

    for row in out_of_schema:
        if row["overlaps_gold_ids"]:
            error_rows.append(
                {
                    "model": row["model"],
                    "error_type": "wrong_type_or_out_of_schema",
                    "text": row["text"],
                    "label": row["label"],
                    "start": row["start"],
                    "end": row["end"],
                    "gold_id": row["overlaps_gold_ids"],
                    "gold_text": row["overlaps_gold_text"],
                    "gold_type": row["overlaps_gold_types"],
                    "gold_identifier": row["overlaps_gold_identifiers"],
                    "details": row["note"],
                }
            )

    error_fields = [
        "model",
        "error_type",
        "text",
        "label",
        "start",
        "end",
        "gold_id",
        "gold_text",
        "gold_type",
        "gold_identifier",
        "details",
    ]
    with (out_dir / "ner_errors.csv").open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=error_fields)
        writer.writeheader()
        writer.writerows(error_rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--abstract",
        type=Path,
        default=Path("data/part5/pubmed_abstract.txt"),
        help="Path to the PubMed abstract text file.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("data/part5"),
        help="Directory for preprocessing and prediction outputs.",
    )
    parser.add_argument(
        "--gold",
        type=Path,
        default=Path("data/part5/ner_gold.csv"),
        help="Gold-standard CSV; evaluation is skipped if it does not exist.",
    )
    parser.add_argument(
        "--models",
        default=",".join(MODELS),
        help=f"Comma-separated model keys (default: {','.join(MODELS)}).",
    )
    args = parser.parse_args()

    model_keys = [key.strip() for key in args.models.split(",") if key.strip()]
    unknown = set(model_keys) - set(MODELS)
    if unknown:
        raise SystemExit(f"Unknown model key(s): {sorted(unknown)}")

    raw = args.abstract.read_text(encoding="utf-8")
    text = clean_text(raw)

    out_dir: Path = args.out_dir
    pre_dir = out_dir / "preprocessed"
    pre_dir.mkdir(parents=True, exist_ok=True)

    (pre_dir / "abstract_clean.txt").write_text(text + "\n", encoding="utf-8")

    core_nlp = load_pipeline(MODELS["core"], keep_parser=True)
    core_doc = core_nlp(text)
    sentences = list(core_doc.sents)

    write_sentences(pre_dir / "sentences.csv", sentences)
    write_tokens(pre_dir / "tokens.csv", core_doc)

    predictions = collect_predictions(text, model_keys, core_doc)
    write_predictions(out_dir / "ner_predictions.csv", predictions)

    per_model = Counter(row["model"] for row in predictions)
    per_label = Counter((row["model"], row["label"]) for row in predictions)

    summary = {
        "abstract_file": str(args.abstract),
        "clean_file": str(pre_dir / "abstract_clean.txt"),
        "raw_chars": len(raw),
        "clean_chars": len(text),
        "raw_equals_clean": raw == text,
        "n_sentences": len(sentences),
        "n_tokens": sum(len(sent) for sent in sentences),
        "models": model_keys,
        "n_predictions": len(predictions),
        "predictions_per_model": dict(sorted(per_model.items())),
        "predictions_per_model_label": {
            f"{model}:{label}": count
            for (model, label), count in sorted(per_label.items())
        },
    }
    (out_dir / "ner_run_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )

    print(f"cleaned text: {len(text)} chars, {len(sentences)} sentences")
    print(f"predictions: {len(predictions)}")
    for model in model_keys:
        print(f"  {model}: {per_model.get(model, 0)}")

    if args.gold.exists():
        gold = load_gold(args.gold)
        for item in gold:
            actual = text[item["start"]:item["end"]]
            if actual != item["text"]:
                raise SystemExit(
                    f"Gold span mismatch for gold_id={item['gold_id']}: "
                    f"{actual!r} != {item['text']!r}"
                )
        all_summaries: list[dict] = []
        all_matches: list[dict] = []
        all_out_of_schema: list[dict] = []
        for model in model_keys:
            model_predictions = [row for row in predictions if row["model"] == model]
            model_summary, model_matches, model_out = evaluate_model(
                model, model_predictions, gold
            )
            all_summaries.append(model_summary)
            all_matches.extend(model_matches)
            all_out_of_schema.extend(model_out)

        write_evaluation(
            out_dir, all_summaries, all_matches, all_out_of_schema
        )

        print(f"\nevaluation against {args.gold} ({len(gold)} gold mentions)")
        print(
            f"{'model':12s} {'scoring':20s} {'gold':>4s} {'pred':>4s} "
            f"{'TP':>3s} {'FP':>3s} {'FN':>3s} {'P':>6s} {'R':>6s} {'F1':>6s}  (relaxed)"
        )
        for row in all_summaries:
            print(
                f"{row['model']:12s} {row['scoring']:20s} "
                f"{row['n_gold']:4d} {row['n_scored_predictions']:4d} "
                f"{row['tp_relaxed']:3d} {row['fp_relaxed']:3d} "
                f"{row['fn_relaxed']:3d} "
                f"{row['precision_relaxed']:6.3f} "
                f"{row['recall_relaxed']:6.3f} "
                f"{row['f1_relaxed']:6.3f}"
            )
        print(f"wrote {out_dir / 'ner_evaluation_summary.csv'}")
        print(f"wrote {out_dir / 'ner_errors.csv'}")
    else:
        print(f"gold file not found: {args.gold}; evaluation skipped")


if __name__ == "__main__":
    main()
