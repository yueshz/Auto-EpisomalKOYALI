#!/usr/bin/env python3
r"""
Batch runner for Episomalkoyali.py + exact-match homology arm check in another genome FASTA.

For each gene in the input list the script:
  1. Calls Episomalkoyali.design_knockout() which auto-selects:
       - Complete ORF Knockout  (ORF < 500 bp)
       - Premature Stop Insertion  (ORF >= 500 bp)
  2. Writes the standard per-gene output files (.txt, .gb, .png, _gel.png).
  3. Optionally checks whether the upstream/downstream homology arm sequences
     exist (exact match, both strands) in a second reference genome FASTA.

Output (both files are timestamped):
  batch_log_<stamp>.csv        — design OK/FAIL + strategy + sgRNA info + band sizes
  ha_match_summary_<stamp>.csv — HA exact-hit stats per gene (NA if ref not provided)

Usage:
  python batch_koyali.py --input genes.txt --ref_genome other_strain.fasta
  python batch_koyali.py --no_gui --outdir C:\results --input genes.txt
"""

import os
import sys
import csv
import argparse
from datetime import datetime
from typing import List, Optional, Dict, Tuple, Any

# -------------------------
# Optional GUI folder picker
# -------------------------
try:
    import tkinter as tk
    from tkinter import filedialog, messagebox
    HAS_TK = True
except Exception:
    HAS_TK = False


def pick_output_dir(title: str = "Select output folder for KOYALI batch results") -> Optional[str]:
    if not HAS_TK:
        return None
    root = tk.Tk()
    root.withdraw()
    root.attributes("-topmost", True)
    outdir = filedialog.askdirectory(title=title)
    root.destroy()
    outdir = outdir.strip() if isinstance(outdir, str) else ""
    return outdir or None


def ensure_dir(path: str) -> None:
    os.makedirs(path, exist_ok=True)


# -------------------------
# Input parsing (gene list)
# -------------------------
def read_gene_ids_from_txt(path: str) -> List[str]:
    genes: List[str] = []
    with open(path, "r", encoding="utf-8") as f:
        for ln in f:
            ln = ln.strip()
            if not ln or ln.startswith("#"):
                continue
            genes.append(ln)
    return genes


def read_gene_ids_from_excel(path: str, column: str = "gene_id", sheet: Optional[str] = None) -> List[str]:
    """Requires pandas + openpyxl: pip install pandas openpyxl"""
    try:
        import pandas as pd
    except ImportError as e:
        raise ImportError(
            "Excel input requires pandas + openpyxl.\n"
            "Install with: python -m pip install pandas openpyxl"
        ) from e

    df = pd.read_excel(path, sheet_name=sheet)
    if column not in df.columns:
        raise KeyError(f"Column '{column}' not found. Available: {list(df.columns)}")

    genes = df[column].dropna().astype(str).str.strip().tolist()
    return [g for g in genes if g and not g.startswith("#")]


def read_gene_ids(path: str, column: str = "gene_id", sheet: Optional[str] = None) -> List[str]:
    lower = path.lower()
    if lower.endswith(".txt"):
        return read_gene_ids_from_txt(path)
    if lower.endswith(".xlsx") or lower.endswith(".xls"):
        return read_gene_ids_from_excel(path, column=column, sheet=sheet)
    raise ValueError("Unsupported input file type. Use .txt or .xlsx/.xls")


# -------------------------
# FASTA loading (reference genome for HA check)
# -------------------------
def load_fasta_dict(path: str) -> Dict[str, str]:
    seqs: Dict[str, List[str]] = {}
    name: Optional[str] = None
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            else:
                if name is None:
                    raise ValueError("FASTA format error: sequence line before any header.")
                seqs[name].append(line.upper())
    return {k: "".join(v) for k, v in seqs.items()}


# -------------------------
# Exact-match HA check
# -------------------------
def _find_all_occurrences(seq: str, pattern: str) -> List[int]:
    hits: List[int] = []
    start = 0
    while True:
        idx = seq.find(pattern, start)
        if idx == -1:
            break
        hits.append(idx)
        start = idx + 1
    return hits


def find_exact_hits_both_strands(
    arm: str,
    ref: Dict[str, str],
    revcomp_fn,
) -> List[Tuple[str, int, str]]:
    """
    Search arm and revcomp(arm) across all contigs in ref.
    Returns list of (contig, pos_0based, strand) where strand is '+' for direct
    match and '-' for reverse-complement match.
    """
    q = arm.upper()
    hits: List[Tuple[str, int, str]] = []

    for contig, seq in ref.items():
        for pos0 in _find_all_occurrences(seq, q):
            hits.append((contig, pos0, "+"))

    rc = revcomp_fn(q)
    if rc != q:
        for contig, seq in ref.items():
            for pos0 in _find_all_occurrences(seq, rc):
                hits.append((contig, pos0, "-"))

    return hits


def summarize_hits(hits: List[Tuple[str, int, str]], max_preview: int = 3) -> Tuple[bool, int, str]:
    if not hits:
        return False, 0, ""
    preview = hits[:max_preview]
    detail = "; ".join(f"{ctg}:{pos0+1}({strand})" for ctg, pos0, strand in preview)
    if len(hits) > max_preview:
        detail += f"; ... (+{len(hits) - max_preview} more)"
    return True, len(hits), detail


# -------------------------
# Main batch logic
# -------------------------
def main():
    parser = argparse.ArgumentParser(description="Batch KOYALI runner + HA exact-match check")

    # Gene list input
    parser.add_argument("--input",  required=True, help="Gene list file (.txt or .xlsx/.xls)")
    parser.add_argument("--column", default="gene_id", help="Excel column name (default: gene_id)")
    parser.add_argument("--sheet",  default=None,      help="Excel sheet name (default: first sheet)")

    # Reference files used by Episomalkoyali
    parser.add_argument("--genome", default="W29_genome.fasta", help="W29 genome FASTA")
    parser.add_argument("--gff",    default="W29_annotation.gff", help="W29 annotation GFF")

    # Design parameter
    parser.add_argument("--arm_len", type=int, default=162,
                        help="Homology arm length in bp (default: 162)")

    # Output directory
    parser.add_argument("--no_gui", action="store_true",
                        help="Disable GUI folder picker; must supply --outdir")
    parser.add_argument("--outdir", default=None,
                        help="Output directory (required when --no_gui is set)")

    # HA cross-check against a second genome
    parser.add_argument("--ref_genome", default=None,
                        help="Second-strain reference FASTA for homology arm exact-match check")
    parser.add_argument("--ha_preview_hits", type=int, default=3,
                        help="Number of hit locations to preview in HA summary CSV (default: 3)")

    args = parser.parse_args()

    # --- Import Episomalkoyali ---
    try:
        import Episomalkoyali as koyali
    except Exception as e:
        print(f"ERROR: Could not import Episomalkoyali.py: {e}")
        sys.exit(1)

    # --- Output directory ---
    if args.no_gui:
        if not args.outdir:
            print("ERROR: --outdir is required when using --no_gui")
            sys.exit(1)
        outdir = args.outdir
    else:
        outdir = pick_output_dir()
        if not outdir:
            if HAS_TK:
                print("No output directory selected. Exiting.")
                sys.exit(0)
            print("GUI not available. Re-run with --no_gui --outdir <folder>.")
            sys.exit(1)

    ensure_dir(outdir)

    # --- Optional second-strain reference for HA check ---
    ref_genome: Optional[Dict[str, str]] = None
    if args.ref_genome:
        print(f"[HA] Loading reference genome: {args.ref_genome}")
        ref_genome = load_fasta_dict(args.ref_genome)
        print(f"[HA] Loaded {len(ref_genome)} contigs.")
    else:
        print("[HA] No --ref_genome provided: HA checking will be skipped (reported as NA).")

    # --- Load W29 reference files once ---
    koyali.ensure_reference_files(args.genome, args.gff)
    genome = koyali.load_genome_fasta(args.genome)
    genes  = koyali.load_annotation_gff(args.gff)

    # --- Read gene list ---
    gene_list = read_gene_ids(args.input, column=args.column, sheet=args.sheet)
    if not gene_list:
        print("ERROR: No gene IDs found in input.")
        sys.exit(1)

    stamp           = datetime.now().strftime("%Y%m%d_%H%M%S")
    batch_log_path  = os.path.join(outdir, f"batch_log_{stamp}.csv")
    ha_summary_path = os.path.join(outdir, f"ha_match_summary_{stamp}.csv")

    print("\n============================================================")
    print(f"Output directory: {outdir}")
    print(f"Genes to process: {len(gene_list)}")
    print(f"Arm length:       {args.arm_len} bp")
    print(f"HA checking:      {'ON  → ' + args.ref_genome if ref_genome is not None else 'OFF'}")
    print("============================================================")

    batch_rows: List[Dict[str, Any]] = []
    ha_rows:    List[Dict[str, Any]] = []

    for idx, gid in enumerate(gene_list, start=1):
        gid = gid.strip()
        if not gid:
            continue

        print(f"\n[{idx}/{len(gene_list)}] {gid}")

        # Default HA row (filled in even on failure so every gene appears in both CSVs)
        ha_row: Dict[str, Any] = {
            "gene_id":            gid,
            "design_status":      "",
            "design_reason":      "",
            "strategy":           "NA",
            "ref_genome_provided": bool(ref_genome is not None),
            "up_arm_len":         "",
            "down_arm_len":       "",
            "up_arm_found":       "NA",
            "up_arm_hits":        "NA",
            "up_arm_locations":   "NA",
            "down_arm_found":     "NA",
            "down_arm_hits":      "NA",
            "down_arm_locations": "NA",
            "both_arms_found":    "NA",
        }

        if gid not in genes:
            reason = "Gene not found in GFF"
            print(f"  FAIL: {reason}")
            batch_rows.append({"gene_id": gid, "status": "FAIL", "reason": reason})
            ha_row["design_status"] = "FAIL"
            ha_row["design_reason"] = reason
            ha_rows.append(ha_row)
            continue

        try:
            design = koyali.design_knockout(
                genome=genome,
                gene=genes[gid],
                arm_len=args.arm_len,
            )

            # Write per-gene output files
            base = os.path.join(outdir, f"{gid}_koyali_cassette")
            koyali.write_design_report(design, f"{base}.txt")
            koyali.write_genbank(design,        f"{base}.gb")

            orf_len = design.gene.end - design.gene.start + 1
            print(f"  OK: strategy={design.mode} | orf={orf_len}bp | "
                  f"method={design.sgrna.method} | score={design.sgrna.score}")

            batch_rows.append({
                "gene_id":         gid,
                "status":          "OK",
                "strategy":        design.mode,
                "orf_len_bp":      orf_len,
                "method":          design.sgrna.method,
                "score":           design.sgrna.score,
                "protospacer":     design.sgrna.protospacer,
                "stop_insert":     design.stop_insert,
                "unedited_bp":     design.band_size_unedited,
                "edited_bp":       design.band_size_ko,
                "output_prefix":   base,
            })

            ha_row["design_status"] = "OK"
            ha_row["design_reason"] = ""
            ha_row["strategy"]      = design.mode
            ha_row["up_arm_len"]    = len(design.upstream_arm)
            ha_row["down_arm_len"]  = len(design.downstream_arm)

            # HA exact-match check (only when ref genome is provided)
            if ref_genome is not None:
                up_hits   = find_exact_hits_both_strands(design.upstream_arm,   ref_genome, koyali.revcomp)
                down_hits = find_exact_hits_both_strands(design.downstream_arm, ref_genome, koyali.revcomp)

                up_ok,   up_n,   up_detail   = summarize_hits(up_hits,   max_preview=args.ha_preview_hits)
                down_ok, down_n, down_detail = summarize_hits(down_hits, max_preview=args.ha_preview_hits)

                ha_row["up_arm_found"]       = up_ok
                ha_row["up_arm_hits"]        = up_n
                ha_row["up_arm_locations"]   = up_detail or ""
                ha_row["down_arm_found"]     = down_ok
                ha_row["down_arm_hits"]      = down_n
                ha_row["down_arm_locations"] = down_detail or ""
                ha_row["both_arms_found"]    = bool(up_ok and down_ok)

                print(f"  [HA] UP arm:   {'PASS' if up_ok else 'FAIL'} (hits={up_n}) {up_detail}")
                print(f"  [HA] DOWN arm: {'PASS' if down_ok else 'FAIL'} (hits={down_n}) {down_detail}")

            ha_rows.append(ha_row)

        except Exception as e:
            reason = str(e)
            print(f"  FAIL: {reason}")
            batch_rows.append({"gene_id": gid, "status": "FAIL", "reason": reason})
            ha_row["design_status"] = "FAIL"
            ha_row["design_reason"] = reason
            ha_rows.append(ha_row)

    # --- Write batch log CSV ---
    batch_fields = [
        "gene_id", "status", "strategy", "orf_len_bp", "method", "score",
        "protospacer", "stop_insert", "unedited_bp", "edited_bp", "output_prefix", "reason",
    ]
    with open(batch_log_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=batch_fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(batch_rows)

    # --- Write HA summary CSV ---
    ha_fields = [
        "gene_id",
        "design_status",
        "design_reason",
        "strategy",
        "ref_genome_provided",
        "up_arm_len",
        "up_arm_found",
        "up_arm_hits",
        "up_arm_locations",
        "down_arm_len",
        "down_arm_found",
        "down_arm_hits",
        "down_arm_locations",
        "both_arms_found",
    ]
    with open(ha_summary_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=ha_fields)
        w.writeheader()
        for r in ha_rows:
            w.writerow({k: r.get(k, "") for k in ha_fields})

    # --- Summary ---
    n_ok   = sum(1 for r in batch_rows if r.get("status") == "OK")
    n_fail = sum(1 for r in batch_rows if r.get("status") == "FAIL")
    n_ko   = sum(1 for r in batch_rows if r.get("strategy") == "complete_KO")
    n_stop = sum(1 for r in batch_rows if r.get("strategy") == "premature_stop")

    print("\n============================================================")
    print(f"Done.  OK={n_ok}  FAIL={n_fail}  (complete_KO={n_ko}, premature_stop={n_stop})")
    print(f"Batch log:   {batch_log_path}")
    print(f"HA summary:  {ha_summary_path}")
    print("============================================================")

    # Optional completion popup
    if not args.no_gui and HAS_TK:
        try:
            root = tk.Tk()
            root.withdraw()
            messagebox.showinfo(
                "KOYALI Batch Done",
                f"Finished {len(gene_list)} genes.\n"
                f"OK={n_ok}  FAIL={n_fail}\n"
                f"complete_KO={n_ko}  premature_stop={n_stop}\n\n"
                f"Batch log:\n{batch_log_path}\n\n"
                f"HA summary:\n{ha_summary_path}"
            )
            root.destroy()
        except Exception:
            pass


if __name__ == "__main__":
    main()
