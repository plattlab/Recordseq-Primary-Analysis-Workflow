# Tanmay Tanna, Florian Hugi
# 2026
# Parses featureCounts logs to diagnose failures or configuration issues.
# Classifies errors and reports them to a TSV status file.
# Used in rule: featurecounts
import argparse
import re
import sys
from pathlib import Path

ANN_BANNER_RE = re.compile(r"Annotation\s*:\s*(.+?)\s*\((?:GTF|GFF3)\)", re.IGNORECASE)
ANN_LOAD_RE = re.compile(r"Load annotation file\s+([^\s]+)", re.IGNORECASE)

SPECIFIED_ATTR_RE = re.compile(
    r"The specified (?:gene identifier )?attribute is '([^']+)'", re.IGNORECASE
)
EXAMPLE_ATTR_RE = re.compile(r"An example of attributes .* is '([^']+)'", re.IGNORECASE)

FEATURETYPE_LINE_RE = re.compile(
    r"(?:Unrecognized|Unknown).*feature type", re.IGNORECASE
)
SPECIFIED_FT_RE = re.compile(
    r"(?:specified|feature)\s*type\s*(?:is|:)\s*'([^']+)'", re.IGNORECASE
)

SEQNAME_MISMATCH_RE = re.compile(
    r"(chromosome names.*do not match|different naming convention|Unknown (?:chromosome|contig|seqid))",
    re.IGNORECASE,
)


def extract_annotation_path(text: str):
    """
    Extracts the annotation file path from log text.
    """
    m = ANN_BANNER_RE.search(text) or ANN_LOAD_RE.search(text)
    return m.group(1).strip() if m else None


def extract_specified_attr(text: str):
    """
    Extracts the attribute specified in the log text.
    """
    m = SPECIFIED_ATTR_RE.search(text)
    return m.group(1).strip() if m else None


def extract_example_attr(text: str):
    """
    Extracts an example attribute from the log text.
    """
    m = EXAMPLE_ATTR_RE.search(text)
    return m.group(1).strip() if m else None


def extract_specified_featuretype(text: str):
    """
    Extracts the feature type specified in the log text.
    """
    m = SPECIFIED_FT_RE.search(text)
    return m.group(1).strip() if m else None


def classify_specific(text: str):
    """
    Checks for specific error patterns in the log text.
    """
    """
    Checks for specific error patterns in the log text.
    """
    if re.search(r"failed to find the gene identifier attribute", text, re.IGNORECASE):
        ann = extract_annotation_path(text)
        attr = extract_specified_attr(text)
        example = extract_example_attr(text)
        parts = []
        if ann:
            parts.append(f"Annotation {ann}")
        else:
            parts.append("Annotation (unknown)")
        parts.append(f"requested attribute '{attr or '?'}' not found")
        if example:
            parts.append(f"example present: '{example}'")
        reason = ": ".join(parts[:-1]) + (f" ({parts[-1]})" if len(parts) > 2 else "")
        return ("FAIL", "HARD", reason)

        return ("FAIL", "HARD", reason)

    if FEATURETYPE_LINE_RE.search(text):
        ann = extract_annotation_path(text)
        ft = extract_specified_featuretype(text)
        msg = "Requested feature type not present"
        if ft:
            msg += f" ('{ft}')"
        if ann:
            msg = f"Annotation {ann}: {msg}"
        return ("FAIL", "HARD", msg)

        return ("FAIL", "HARD", msg)

    if SEQNAME_MISMATCH_RE.search(text):
        ann = extract_annotation_path(text)
        msg = "Reference/annotation naming mismatch"
        if ann:
            msg = f"Annotation {ann}: {msg}"
        return ("FAIL", "HARD", msg)

    return None


PATTERNS = [
    (
        r"(GFF3|GTF).*parse.*(error|fail|invalid)",
        "annotation-parse-error",
        "HARD",
        "Annotation file appears malformed.",
    ),
    (
        r"(Missing|No) attribute.*(ID|Parent)",
        "gff3-missing-attributes",
        "HARD",
        "GFF3 feature missing required ID/Parent.",
    ),
    (
        r"(Unknown|Unrecognized) (chromosome|contig|reference|seqid|sequence name)",
        "seqname-mismatch",
        "HARD",
        "Seqnames in BAM do not match annotation/reference.",
    ),
    (
        r"(chromosome names.*do not match|different naming convention)",
        "seqname-mismatch",
        "HARD",
        "Reference/annotation naming mismatch.",
    ),
    (
        r"(Found 0 features|No features were found|No valid features)",
        "no-features",
        "HARD",
        "Selected feature type/ID not present.",
    ),
    (
        r"(Unknown attribute|attribute.*not found).*?(gene_id|ID|Parent|Name)",
        "attribute-missing",
        "HARD",
        "Requested attribute key not found in annotation.",
    ),
    (
        r"(Unrecognized feature type|feature type.*not found)",
        "featuretype-missing",
        "HARD",
        "Requested feature type not present in annotation.",
    ),
    (
        r"(no (SA|BAM|SAM) header|invalid BAM|EOF|truncated file)",
        "bam-invalid",
        "HARD",
        "Input BAM is invalid or missing header.",
    ),
    (
        r"(input files.*have different.*header|inconsistent reference)",
        "bam-header-mismatch",
        "HARD",
        "BAM header inconsistent with reference/annotation.",
    ),
    (
        r"(Only\s*\d+%.*assigned|Assigned\s*0\.0%)",
        "low-assignment",
        "SOFT",
        "Very low feature assignment by featureCounts.",
    ),
    (
        r"(KeyError|ValueError|IndexError|FileNotFoundError|PermissionError|Traceback)",
        "wrapper-exception",
        "HARD",
        "Wrapper script raised an exception.",
    ),
]


def classify_generic(text: str):
    """
    Checks for generic error patterns in the log text using a predefined list.
    """
    hits = []
    for pat, cat, severity, msg in PATTERNS:
        if re.search(pat, text, flags=re.IGNORECASE | re.MULTILINE):
            hits.append((cat, severity, msg))
    if hits:
        sev = "HARD" if any(sev == "HARD" for _, sev, _ in hits) else "SOFT"
        seen = set()
        reasons = []
        for cat, _, msg in hits:
            if cat not in seen:
                seen.add(cat)
                reasons.append(msg)
        return ("FAIL", sev, "; ".join(reasons)[:500])
    if re.search(
        r"(Successfully|completed|wrote|finish|done|assigned)", text, re.IGNORECASE
    ):
        return ("ok", "INFO", "featureCounts completed")
    if re.search(r"(error|fail|exception|traceback)", text, re.IGNORECASE):
        return ("FAIL", "HARD", "An error occurred but did not match known patterns.")
    return ("ok", "INFO", "featureCounts completed")


def append_row(
    status_tsv: Path, rule: str, sample: str, status: str, severity: str, reason: str
):
    """
    Appends a status row to the TSV file.
    """
    status_tsv.parent.mkdir(parents=True, exist_ok=True)
    with status_tsv.open("a", encoding="utf-8") as f:
        f.write("\t".join([rule, sample, status, severity, reason]) + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--log", required=True, help="featureCounts stdout/stderr log path")
    ap.add_argument(
        "--status-tsv",
        required=True,
        help="TSV to append a single diagnostic row to (status/…/featurecounts.tsv)",
    )
    ap.add_argument(
        "--sample",
        default="ALL_SAMPLES",
        help="Value to place in the 'sample' column (default ALL_SAMPLES)",
    )
    args = ap.parse_args()

    log_path = Path(args.log)
    text = log_path.read_text(errors="replace") if log_path.exists() else ""

    # First try specific, then generic
    res = classify_specific(text)
    if res is None:
        res = classify_generic(text)
    status, severity, reason = res

    append_row(
        Path(args.status_tsv), "featurecounts", args.sample, status, severity, reason
    )

    if status.upper() == "FAIL" and severity.upper() == "HARD":
        sys.exit(2)
    sys.exit(0)


if __name__ == "__main__":
    main()
