# Tanmay Tanna, Florian Hugi
# 2026
# Aggregates status reports from various pipeline steps and generates a summary diagnostic report.
# Parses log files and status TSVs to determine success/failure of pipeline steps.
# Used in rule: aggregate_status
import argparse
import csv
import re
import sys
import io
from pathlib import Path
from collections import Counter, defaultdict
from datetime import datetime

GLOBAL_RULES = {"prepare_bowtie_indices", "featurecounts", "spacer_counts_merge"}

RULE_ORDER = [
    "run_fastqc_trimmomatic",
    "fastq_to_fasta",
    "spacer_extractor",
    "spacer_counts",
    "bowtie_alignment",
]
ORDER_INDEX = {r: i for i, r in enumerate(RULE_ORDER)}


def rule_rank(rule: str) -> int:
    """
    Returns the rank index of a rule for sorting purposes.
    """
    return ORDER_INDEX.get(rule, 10_000)


OOM_PAT = re.compile(r"(Out Of Memory|oom_kill|oom-kill)", re.IGNORECASE)
DISK_PAT = re.compile(r"(No space left on device|Disk quota exceeded)", re.IGNORECASE)
TIME_PAT = re.compile(
    r"(TIME LIMIT|time limit|CANCELLED.*time limit|job timed out|DUE TO TIME LIMIT)",
    re.IGNORECASE,
)
LOCK_PAT = re.compile(
    r"(LockException|Directory cannot be locked|directory.*already locked)",
    re.IGNORECASE,
)
FAIL_PAT = re.compile(
    r"(Error in rule|FAILED\b|returned non-zero exit status|non-zero exit code|Segmentation fault|^Killed$|syntax error:|unexpected EOF)",
    re.IGNORECASE | re.MULTILINE,
)


def _normalize_rule_name(name: str) -> str:
    """
    Normalizes rule names to snake_case.
    """
    name = name.replace("-", "_")
    name = re.sub(r"(?<!^)(?=[A-Z])", "_", name).lower()
    return name


def read_text(p: Path) -> str:
    try:
        return p.read_text(errors="replace")
    except Exception:
        return ""


def run_samples(exp: Path) -> set[str] | None:
    """
    The samples of the run, from intermediates/samples.txt (written by the
    Snakefile's sample_list rule): the names after lane merging, wherever
    datafolder is. None if the file is missing (a run that stopped before
    writing it, or one made with an older version of the workflow).
    """
    p = exp / "intermediates" / "samples.txt"
    if not p.exists():
        return None
    return {l.strip() for l in read_text(p).splitlines() if l.strip()}


def current_samples_from_fastqs(exp: Path) -> set[str]:
    """
    The samples of the run: intermediates/samples.txt if present, otherwise
    the FASTQ files in <experimentfolder>/fastqs.
    """
    listed = run_samples(exp)
    if listed is not None:
        return listed
    fq_dir = exp / "fastqs"
    if not fq_dir.exists():
        return set()
    names = set()
    for p in fq_dir.glob("*.fastq.gz"):
        names.add(p.stem.replace(".fastq", ""))
    return names


def _yaml_value(path: Path, key: str) -> str | None:
    """
    Minimal, robust 'key: value' parser for config/config.yaml without requiring PyYAML.
    Returns the string value for the first matching top-level key, sans quotes and comments.
    """
    try:
        with io.open(path, "r", encoding="utf-8") as f:
            for line in f:
                if re.match(rf"^\s*{re.escape(key)}\s*:", line):
                    line = line.split("#", 1)[0]
                    val = line.split(":", 1)[1].strip()
                    if (val.startswith("'") and val.endswith("'")) or (
                        val.startswith('"') and val.endswith('"')
                    ):
                        val = val[1:-1].strip()
                    return val
    except Exception:
        return None
    return None


def _collect_current_samples(repo_root: Path, exp: Path | None = None) -> set[str]:
    """
    The samples of the run: intermediates/samples.txt if present (see
    run_samples), otherwise inferred from config/config.yaml:datafolder by
    listing FASTQs (*.fastq.gz / *.fq.gz / *.fastq / *.fq).
    """
    if exp is not None:
        listed = run_samples(exp)
        if listed is not None:
            return listed
    cfg = repo_root / "config" / "config.yaml"
    datafolder = _yaml_value(cfg, "datafolder")
    if not datafolder:
        return set()
    fastq_dir = Path(datafolder)
    if not fastq_dir.exists():
        return set()

    patts = ("*.fastq.gz", "*.fq.gz", "*.fastq", "*.fq")
    files = []
    for patt in patts:
        files.extend(fastq_dir.glob(patt))

    def strip_fastq_suffix(name: str) -> str:
        for suf in (".fastq.gz", ".fq.gz", ".fastq", ".fq"):
            if name.endswith(suf):
                return name[: -len(suf)]
        return name

    samples = {strip_fastq_suffix(p.name) for p in files}
    return samples


def _parse_status_file(p: Path):
    """Return (status, severity) from a status TSV, or (None,None)."""
    try:
        txt = p.read_text(errors="replace")
    except Exception:
        return None, None
    kv = {}
    for ln in txt.splitlines():
        if not ln.strip():
            continue
        k, *v = ln.split("\t")
        if v:
            kv[k.strip().lower()] = "\t".join(v).strip()
    if {"sample", "rule", "status"} <= kv.keys():
        return kv.get("status", "").lower(), kv.get("severity", "").lower()

    for ln in txt.splitlines():
        if ln.strip() and not ln.strip().endswith(":"):
            parts = re.split(r"\t+|\s{2,}|\s", ln.strip())
            if len(parts) >= 3:
                status = parts[2].lower()
                severity = parts[3].lower() if len(parts) > 3 else ""
                return status, severity
    return None, None


def _ok_after(
    exp: Path, rule: str, log_mtime: float, sample: str | None = None
) -> bool:
    """
    True if we find a status TSV for this rule (and sample if given) that is OK (or soft)
    and whose mtime >= log_mtime.
    """
    candidates = []
    if sample and sample not in {"", "ALL_SAMPLES"}:
        candidates.append(exp / "status" / sample / f"{rule}.tsv")
    candidates.append(exp / "status" / f"{rule}.tsv")
    candidates.append(exp / "status" / "aggregate" / f"{rule}.tsv")

    for p in candidates:
        if p.exists():
            st, sev = _parse_status_file(p)
            try:
                m = p.stat().st_mtime
            except Exception:
                m = 0
            if m >= log_mtime:
                if (st in {"ok", "success"}) or (sev == "soft"):
                    return True
    return False


def parse_kv_tsv(p: Path):
    d = {}
    for ln in read_text(p).splitlines():
        if not ln.strip():
            continue
        k, *v = ln.split("\t")
        if not v:
            continue
        d[k.strip().lower()] = "\t".join(v).strip()
    if {"sample", "rule", "status"} <= d.keys():
        return {
            "sample": d.get("sample", ""),
            "rule": d.get("rule", ""),
            "status": d.get("status", ""),
            "severity": d.get("severity", ""),
            "reason": d.get("reason", ""),
            "timestamp": d.get("timestamp", ""),
            "job_slurm_id": d.get("job_slurm_id", ""),
        }
    return None


def parse_row_tsv(p: Path):
    lines = [
        ln
        for ln in read_text(p).splitlines()
        if ln.strip() and not ln.strip().endswith(":")
    ]
    if not lines:
        return None
    parts = re.split(r"\t+|\s{2,}|\s", lines[0].strip())
    if len(parts) < 3:
        return None
    rule, sample, status = parts[0:3]
    severity = parts[3] if len(parts) > 3 else ""
    reason = " ".join(parts[4:]) if len(parts) > 4 else ""
    return {
        "sample": sample,
        "rule": rule,
        "status": status,
        "severity": severity,
        "reason": reason,
        "timestamp": "",
        "job_slurm_id": "",
    }


def normalize_row(rec: dict, src_path: Path):
    rec = rec.copy()
    rec["path"] = str(src_path)

    if isinstance(rec.get("severity"), str):
        rec["severity"] = rec["severity"].strip().lower()
    if isinstance(rec.get("status"), str):
        s = rec["status"].strip().lower()
        rec["status"] = (
            "ok"
            if s in {"ok", "success"}
            else ("error" if s in {"fail", "failed", "error"} else (s or ""))
        )

    parent = src_path.parent.name
    sample = (rec.get("sample") or "").strip()

    rule = _normalize_rule_name((rec.get("rule") or "").strip())
    rec["rule"] = rule

    if (
        parent == "aggregate"
        or sample in {"ALL_SAMPLES", "genome"}
        or rule in GLOBAL_RULES
    ):
        rec["file_id"] = "ALL_SAMPLES"
        rec["sample"] = "ALL_SAMPLES"
    else:
        rec["file_id"] = sample or (parent if parent != "aggregate" else "ALL_SAMPLES")

    if not rec.get("timestamp"):
        try:
            rec["timestamp"] = (
                datetime.fromtimestamp(src_path.stat().st_mtime).isoformat(
                    timespec="seconds"
                )
                + "Z"
            )
        except Exception:
            pass

    return rec


def collect_status_tsv(status_root: Path):
    rows = []
    for p in status_root.rglob("*.tsv"):
        rec = parse_kv_tsv(p) or parse_row_tsv(p)
        if rec:
            rows.append(normalize_row(rec, p))
    return rows


def collect_master_rows(repo_root: Path) -> list[dict]:
    rows = []
    log_dir = repo_root / ".snakemake" / "log"
    if not log_dir.exists():
        return rows
    try:
        newest = max(
            log_dir.glob("*.log"), key=lambda p: p.stat().st_mtime, default=None
        )
    except Exception:
        newest = None
    if not newest:
        return rows

    txt = read_text(newest)
    if LOCK_PAT.search(txt):
        rows.append(
            normalize_row(
                {
                    "sample": "ALL_SAMPLES",
                    "rule": "snakemake",
                    "status": "error",
                    "severity": "hard",
                    "reason": "Snakemake working directory is locked. Run 'snakemake --unlock' in the working directory and re-start the pipeline.",
                    "timestamp": "",
                    "job_slurm_id": "",
                },
                newest,
            )
        )
    return rows


def _extract_rule_sample_from_path(p: Path, exp_slurm: Path) -> tuple[str, str]:
    """
    Prefer per-sample layouts and extract (rule, sample):

    1) .snakemake/slurm_logs/<rule>/<sample>/*.log  -> (rule, sample)
    2) <EXP>/slurm/<sample>.<rule>.log              -> (rule, sample)
    3) .snakemake/slurm_logs/rule_<RULE>/*.log      -> (rule, 'ALL_SAMPLES')
    4) fallback: p.stem                              -> (stem, 'ALL_SAMPLES')
    """
    parts = list(p.parts)

    if "slurm_logs" in parts:
        try:
            i = parts.index("slurm_logs")
            maybe_rule = parts[i + 1] if i + 1 < len(parts) else ""
            maybe_sample = parts[i + 2] if i + 2 < len(parts) else ""
            if maybe_rule and maybe_sample and p.suffix == ".log":
                return maybe_rule, maybe_sample
        except Exception:
            pass

    if exp_slurm in p.parents:
        name = p.name
        if name.endswith(".log") and name.count(".") >= 2:
            sample, rest = name.split(".", 1)
            rule = rest.rsplit(".log", 1)[0].split(".", 1)[0]
            return _normalize_rule_name(rule), sample

    if "slurm_logs" in parts:
        try:
            i = parts.index("slurm_logs")
            rule_dir = parts[i + 1] if i + 1 < len(parts) else ""
            if rule_dir.startswith("rule_"):
                return _normalize_rule_name(rule_dir[len("rule_") :]), "ALL_SAMPLES"
        except Exception:
            pass

    return _normalize_rule_name(p.stem), "ALL_SAMPLES"


def collect_system_rows(exp: Path, allowed_samples: set[str]) -> list[dict]:
    """
    Scan SLURM logs and produce at most one row per (sample, rule) using the *newest* log.
    Only consider logs where 'sample' ∈ allowed_samples (the run's samples),
    unless the sample is 'ALL_SAMPLES' and the rule is GLOBAL (e.g., legacy layout).
    Suppress stale errors if a newer OK/soft TSV exists for that (sample, rule).
    """
    rows = []
    samples_now = current_samples_from_fastqs(exp)
    exp_slurm = exp / "slurm"
    smk_slurm = Path(".snakemake") / "slurm_logs"

    candidates = []
    if exp_slurm.exists():
        candidates.extend(exp_slurm.glob("*.log"))
    if smk_slurm.exists():
        candidates.extend(smk_slurm.rglob("*.log"))

    newest: dict[tuple[str, str], tuple[float, Path]] = {}
    for p in set(candidates):
        try:
            m = p.stat().st_mtime
        except Exception:
            continue
        rule, sample = _extract_rule_sample_from_path(p, exp_slurm)
        if sample not in {"", "ALL_SAMPLES"} and sample not in samples_now:
            continue

        if sample != "ALL_SAMPLES":
            if allowed_samples and (sample not in allowed_samples):
                continue
        else:
            if rule not in GLOBAL_RULES:
                continue

        key = (sample, rule)
        prev = newest.get(key)
        if (prev is None) or (m >= prev[0]):
            newest[key] = (m, p)

    for (sample, rule), (mtime, p) in newest.items():
        txt = read_text(p)
        reason = None
        if OOM_PAT.search(txt):
            reason = "Out Of Memory (SLURM OOM kill)"
        elif DISK_PAT.search(txt):
            reason = "Disk full or quota exceeded"
        elif TIME_PAT.search(txt):
            reason = "Time limit exceeded"
        elif FAIL_PAT.search(txt):
            m = FAIL_PAT.search(txt)
            line = txt.splitlines()[txt[: m.start()].count("\n")] if m else ""
            reason = line.strip() or "generic failure in SLURM log"

        if not reason:
            continue

        if _ok_after(
            exp, rule, mtime, sample=None if sample == "ALL_SAMPLES" else sample
        ):
            continue

        rec = {
            "sample": "ALL_SAMPLES"
            if (sample in {"", "ALL_SAMPLES"} or rule in GLOBAL_RULES)
            else sample,
            "rule": rule,
            "status": "error",
            "severity": "hard",
            "reason": reason,
            "timestamp": "",
            "job_slurm_id": "",
            "path": str(p),
        }
        rows.append(normalize_row(rec, p))

    return rows


def dedup_keep_existing_hard(rows, system_rows):
    """If a (sample,rule) already has a hard/error in rows, drop system duplicate."""
    has_hard = {
        (r.get("sample"), r.get("rule"))
        for r in rows
        if (r.get("severity") == "hard" or r.get("status") == "error")
    }
    out = []
    for r in system_rows:
        key = (r.get("sample"), r.get("rule"))
        if key in has_hard:
            continue
        out.append(r)
    return out


def per_file_summary(rows):
    by_file = defaultdict(list)
    for r in rows:
        by_file[r.get("file_id", "ALL_SAMPLES")].append(r)
    files, counts = [], Counter()
    for fid, recs in by_file.items():
        has_hard = any(
            (r.get("severity", "") == "hard") or (r.get("status", "") == "error")
            for r in recs
        )
        has_soft = any(r.get("severity", "") == "soft" for r in recs)
        fstatus = "error" if has_hard else ("soft" if has_soft else "ok")
        counts[fstatus] += 1
        files.append({"file_id": fid, "status": fstatus, "rules": recs})
    return files, counts


def summarize_common(rows):
    common = [r for r in rows if r.get("file_id") == "ALL_SAMPLES"]
    by_rule = defaultdict(list)
    for r in common:
        by_rule[r.get("rule", "")].append(r)
    items, counts = [], Counter()
    for rule, recs in by_rule.items():
        has_hard = any(
            (r.get("severity", "") == "hard") or (r.get("status", "") == "error")
            for r in recs
        )
        has_soft = any(r.get("severity", "") == "soft" for r in recs)
        status = "error" if has_hard else ("soft" if has_soft else "ok")
        counts[status] += 1
        soft_reasons = [
            r.get("reason", "")
            for r in recs
            if r.get("severity", "") == "soft" and r.get("reason")
        ]
        hard_reasons = [
            r.get("reason", "")
            for r in recs
            if (r.get("severity", "") == "hard" or r.get("status", "") == "error")
            and r.get("reason")
        ]
        items.append(
            {
                "rule": rule or "(unknown)",
                "status": status,
                "soft_reasons": soft_reasons,
                "hard_reasons": hard_reasons,
                "rows": recs,
            }
        )
    return items, counts


def write_outputs(
    exp: Path,
    rows,
    files,
    file_counts,
    success,
    common_items,
    common_counts,
    outbase="diagnosis_summary",
):
    out_dir = exp / "status"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_txt = out_dir / f"{outbase}.txt"
    out_csv = out_dir / f"{outbase}.csv"

    sample_total = sum(file_counts.values())
    common_total = sum(common_counts.values())

    lines = []
    lines.append(f"RUN STATUS: {'SUCCESS' if success else 'FAIL'}")
    lines.append(
        f"Samples: {sample_total} | ok={file_counts.get('ok', 0)} | soft={file_counts.get('soft', 0)} | error={file_counts.get('error', 0)}"
    )
    lines.append(
        f"Common steps: {common_total} | ok={common_counts.get('ok', 0)} | soft={common_counts.get('soft', 0)} | error={common_counts.get('error', 0)}"
    )
    lines.append("")

    if common_counts.get("error", 0) > 0:
        lines.append("COMMON STEPS — HARD FAILURES")
        for item in sorted(
            [x for x in common_items if x["status"] == "error"], key=lambda x: x["rule"]
        ):
            lines.append(f"  • {item['rule']}")
            for r in item["hard_reasons"] or ["(no reason reported)"]:
                lines.append(f"     - HARD: {r}")
            for r in item["soft_reasons"] or []:
                lines.append(f"     - SOFT: {r}")
        lines.append("")
    if common_counts.get("soft", 0) > 0:
        lines.append("COMMON STEPS — SOFT NOTES")
        for item in sorted(
            [x for x in common_items if x["status"] == "soft"], key=lambda x: x["rule"]
        ):
            lines.append(f"  • {item['rule']}")
            for r in item["soft_reasons"] or ["(no reason reported)"]:
                lines.append(f"     - {r}")
        lines.append("")

    if file_counts.get("error", 0) > 0:
        lines.append("PER-SAMPLE — HARD FAILURES")
        for f in sorted(
            [f for f in files if f["status"] == "error"], key=lambda x: x["file_id"]
        ):
            lines.append(f"  • {f['file_id']}")
            hard_rows = [
                r
                for r in f["rules"]
                if (r.get("severity", "") == "hard" or r.get("status", "") == "error")
            ]
            hard_rows.sort(
                key=lambda r: (rule_rank(r.get("rule", "")), r.get("rule", ""))
            )
            for r in hard_rows:
                reason = r.get("reason", "") or "(no reason reported)"
                lines.append(f"     - {r.get('rule', '(unknown)')}: {reason}")
        lines.append("")
    if file_counts.get("soft", 0) > 0:
        lines.append("PER-SAMPLE — SOFT NOTES")
        for f in sorted(
            [f for f in files if f["status"] in {"soft", "ok"}],
            key=lambda x: x["file_id"],
        ):
            soft_rows = [r for r in f["rules"] if r.get("severity", "") == "soft"]
            if not soft_rows:
                continue
            lines.append(f"  • {f['file_id']}")
            soft_rows.sort(
                key=lambda r: (rule_rank(r.get("rule", "")), r.get("rule", ""))
            )
            for r in soft_rows:
                reason = r.get("reason", "") or "(no reason reported)"
                lines.append(f"     - {r.get('rule', '(unknown)')}: {reason}")
        lines.append("")

    out_txt.write_text("\n".join(lines))

    fields = [
        "file_id",
        "sample",
        "rule",
        "status",
        "severity",
        "reason",
        "timestamp",
        "job_slurm_id",
        "path",
        "diag_categories",
        "diag_hints",
    ]
    with out_csv.open("w", newline="") as fo:
        w = csv.DictWriter(fo, fieldnames=fields)
        w.writeheader()
        for r in rows:
            rr = r.copy()
            if isinstance(rr.get("diag_categories"), list):
                rr["diag_categories"] = "|".join(rr["diag_categories"])
            if isinstance(rr.get("diag_hints"), list):
                rr["diag_hints"] = "|".join(rr["diag_hints"])
            rr.setdefault("file_id", rr.get("sample", "") or "ALL_SAMPLES")
            w.writerow({k: rr.get(k, "") for k in fields})

    if success:
        out_dir.joinpath("run_success.txt").write_text("OK\n")
        try:
            out_dir.joinpath("run_failed.txt").unlink(missing_ok=True)
        except Exception:
            pass
    else:
        out_dir.joinpath("run_failed.txt").write_text("HARD_FAILURES\n")
        try:
            out_dir.joinpath("run_success.txt").unlink(missing_ok=True)
        except Exception:
            pass


def post_success_safeguard_incomplete_outputs(
    exp: Path,
    rows: list[dict],
    samples_now: set[str],
    final_output_rel: str,
):
    """
    Minimal safeguard:
    - Only runs if exp/status/run_success.txt == 'OK'
    - If final output missing, walks rules from last to first and
      marks missing per-rule diagnosis TSV(s) as hard failures until a rule is found
      whose diagnosis TSV exists (then stops).
    - Rewrites outputs if it injects any failures.
    """

    status_dir = exp / "status"
    run_success = status_dir / "run_success.txt"
    if not run_success.exists():
        return rows, None, None, None, False

    if run_success.read_text(errors="replace").strip() != "OK":
        return (
            rows,
            None,
            None,
            None,
            False,
        )

    f = (
        exp / final_output_rel
        if final_output_rel
        else (exp / "outputs" / "countsMatrices" / "genomeCounts.txt")
    )
    if f.exists() and f.stat().st_size > 0:
        return rows, None, None, None, False

    reason = "unknown error, outputs incomplete and per rule diagnosis file not present"

    check_order = ["featurecounts"] + list(reversed(RULE_ORDER))

    def _any_status_exists_for_rule(rule: str) -> bool:
        cand = [
            status_dir / "aggregate" / f"{rule}.tsv",
            status_dir / f"{rule}.tsv",
        ]
        for s in samples_now:
            cand.append(status_dir / s / f"{rule}.tsv")
        return any(p.exists() for p in cand)

    def _inject_missing_hard(rule: str):
        if rule in GLOBAL_RULES or rule == "featurecounts":
            synth_path = status_dir / "aggregate" / f"{rule}.tsv"
            rec = {
                "sample": "ALL_SAMPLES",
                "rule": rule,
                "status": "error",
                "severity": "hard",
                "reason": reason,
                "timestamp": "",
                "job_slurm_id": "",
            }
            rows.append(normalize_row(rec, synth_path))
            return

        for s in samples_now:
            p = status_dir / s / f"{rule}.tsv"
            if not p.exists():
                rec = {
                    "sample": s,
                    "rule": rule,
                    "status": "error",
                    "severity": "hard",
                    "reason": reason,
                    "timestamp": "",
                    "job_slurm_id": "",
                }
                rows.append(normalize_row(rec, p))

    changed = False
    for rule in check_order:
        if _any_status_exists_for_rule(rule):
            break
        _inject_missing_hard(rule)
        changed = True
        continue

    if not changed:
        return rows, None, None, None, False

    final_ok = f.exists() and (f.stat().st_size > 0)
    return rows, True, False, final_ok, True


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--experiment", required=True)
    ap.add_argument("--status-dir", default="status")
    ap.add_argument(
        "--final-output",
        default="",
        help="Optional path (relative to experiment) whose presence implies completion.",
    )
    ap.add_argument(
        "--fail-on-hard", action="store_true", help="Exit 1 if any hard failures found."
    )
    ap.add_argument(
        "--repo-root",
        default=".",
        help="Repo root containing config/config.yaml (default: .)",
    )
    args = ap.parse_args()

    exp = Path(args.experiment)
    repo_root = Path(args.repo_root).resolve()
    status_root = exp / args.status_dir

    samples_now = current_samples_from_fastqs(exp)

    def is_current_sample_row(r: dict) -> bool:
        fid = r.get("file_id") or r.get("sample") or ""
        return fid == "ALL_SAMPLES" or fid in samples_now

    rows = collect_status_tsv(status_root) if status_root.exists() else []

    rows += collect_master_rows(repo_root)

    allowed_samples = _collect_current_samples(repo_root, exp)
    system_rows = collect_system_rows(exp, allowed_samples)

    rows = [r for r in rows if is_current_sample_row(r)]
    system_rows = [r for r in system_rows if is_current_sample_row(r)]

    rows += dedup_keep_existing_hard(rows, system_rows)

    # split
    common_rows = [r for r in rows if r.get("file_id") == "ALL_SAMPLES"]
    sample_rows = [r for r in rows if r.get("file_id") != "ALL_SAMPLES"]

    per_sample_files, per_sample_counts = per_file_summary(sample_rows)
    common_items, common_counts = summarize_common(common_rows)

    hard_present = (per_sample_counts.get("error", 0) > 0) or (
        common_counts.get("error", 0) > 0
    )
    final_ok = True
    if args.final_output:
        f = exp / args.final_output
        final_ok = f.exists() and (f.stat().st_size > 0)
    success = (not hard_present) and final_ok

    write_outputs(
        exp,
        rows,
        per_sample_files,
        per_sample_counts,
        success,
        common_items,
        common_counts,
    )

    rows, _, _, _, changed = post_success_safeguard_incomplete_outputs(
        exp=exp,
        rows=rows,
        samples_now=samples_now,
        final_output_rel=(
            args.final_output or "outputs/countsMatrices/genomeCounts.txt"
        ),
    )

    if changed:
        common_rows = [r for r in rows if r.get("file_id") == "ALL_SAMPLES"]
        sample_rows = [r for r in rows if r.get("file_id") != "ALL_SAMPLES"]

        per_sample_files, per_sample_counts = per_file_summary(sample_rows)
        common_items, common_counts = summarize_common(common_rows)

        hard_present = (per_sample_counts.get("error", 0) > 0) or (
            common_counts.get("error", 0) > 0
        )

        f = exp / (args.final_output or "outputs/countsMatrices/genomeCounts.txt")
        final_ok = f.exists() and (f.stat().st_size > 0)
        success = (not hard_present) and final_ok

        write_outputs(
            exp,
            rows,
            per_sample_files,
            per_sample_counts,
            success,
            common_items,
            common_counts,
        )

    if args.fail_on_hard and (hard_present or not final_ok):
        sys.exit(1)


if __name__ == "__main__":
    main()
