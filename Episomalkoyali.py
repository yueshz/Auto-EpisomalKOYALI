#!/usr/bin/env python3
"""
EpisomalKOYALI – cassette designer for Yarrowia lipolytica (W29).
Designs episomal CRISPR cassettes for:
  - Complete ORF knockout  (ORF < 500 bp)
  - Premature stop + frameshift  (ORF >= 500 bp)
sgRNA: CHOPCHOP web (Selenium) with local Doench 2014 fallback.
"""
from datetime import datetime
from dataclasses import dataclass
from typing import Dict, Tuple, Optional, List
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature, FeatureLocation
import os
import argparse
import requests
import zipfile
import tempfile
import shutil
import math
import csv
import time

try:
    from selenium import webdriver
    from selenium.webdriver.chrome.service import Service
    from selenium.webdriver.chrome.options import Options
    from selenium.webdriver.common.by import By
    from selenium.webdriver.support.ui import WebDriverWait
    from selenium.webdriver.support import expected_conditions as EC
    from webdriver_manager.chrome import ChromeDriverManager
    HAS_SELENIUM = True
except ImportError:
    HAS_SELENIUM = False
    print("Warning: 'selenium' not installed. CHOPCHOP automation will be skipped.")


# =========================
# Constants
# =========================

GA_LEFT = "TTCGATTCCGGGTCGGCGCA"
GA_RIGHT = "ATCGCGTGCATTCGCGGCCG"

TRACR_SCAFFOLD = (
    "GTTTTAGAGCTAGAAATAGCAAGTTAAAATAAGGCTAGTCCGTTATCAACTTGA"
    "AAAAGTGGCACCGAGTCGGTGGTGC"
)

TER_RPR1 = "TTTTTTTGTGTGGGTACGGT"

# TGA (in-frame stop codon) + C (net +4 bp insert = +1 frameshift for any read-through)
STOP_INSERT = "TGAC"


# =========================
# Data Structures
# =========================

@dataclass
class GeneInfo:
    gene_id: str
    chrom: str
    start: int  # 1-based, inclusive
    end: int    # 1-based, inclusive
    strand: str # '+' or '-'

@dataclass
class SgRNA:
    protospacer: str
    pam: str
    chrom: str
    cut_pos: int
    strand: str
    score: float = 0.0  # Added to track quality
    method: str = "Local" # Added to track source

@dataclass
class PrimerInfo:
    name: str
    seq: str
    genomic_start: int # 0-based coordinate on genome (for math)
    length: int

@dataclass
class KnockoutDesign:
    gene: GeneInfo
    sgrna: SgRNA
    upstream_arm: str
    downstream_arm: str
    fragment_seq: str
    primers: List[PrimerInfo]
    band_size_unedited: int
    band_size_ko: int
    search_window_seq: str = ""
    mode: str = "complete_KO"   # "complete_KO" or "premature_stop"
    stop_insert: str = ""        # populated only for premature_stop


# =========================
# Reference Files (Restored Original Logic)
# =========================

def ensure_reference_files(genome_path: str, gff_path: str) -> None:
    missing = []
    if not os.path.exists(genome_path): missing.append(genome_path)
    if not os.path.exists(gff_path): missing.append(gff_path)

    if not missing: return

    print("Missing reference file(s). Attempting automatic download...")
    url = (
        "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/"
        "GCF_001761485.1/download"
        "?include_annotation_type=GENOME_FASTA"
        "&include_annotation_type=GENOME_GFF"
        "&hydrated=FULLY_HYDRATED"
    )
    
    try:
        with tempfile.NamedTemporaryFile(suffix=".zip", delete=False) as tmp:
            tmp_path = tmp.name
            resp = requests.get(url, stream=True)
            resp.raise_for_status()
            for chunk in resp.iter_content(chunk_size=8192):
                if chunk: tmp.write(chunk)

        with zipfile.ZipFile(tmp_path, "r") as zf:
            fasta, gff = None, None
            for name in zf.namelist():
                if name.lower().endswith((".fna", ".fasta")): fasta = name
                if name.lower().endswith(".gff"): gff = name
            
            if not fasta or not gff: raise RuntimeError("Files not found in zip.")

            with zf.open(fasta) as src, open(genome_path, "wb") as dst:
                shutil.copyfileobj(src, dst)
            with zf.open(gff) as src, open(gff_path, "wb") as dst:
                shutil.copyfileobj(src, dst)
        os.remove(tmp_path)
    except Exception as e:
        raise FileNotFoundError(f"Download failed: {e}")


def load_genome_fasta(path: str) -> Dict[str, str]:
    return {rec.id: str(rec.seq).upper() for rec in SeqIO.parse(path, "fasta")}


def load_annotation_gff(gff_path: str) -> Dict[str, GeneInfo]:
    genes = {}
    with open(gff_path) as fh:
        for line in fh:
            if line.startswith("#"): continue
            cols = line.strip().split("\t")
            if len(cols) < 9 or cols[2] not in ("gene", "CDS"): continue
            
            # Robust ID parsing from original script
            attrs = {k: v for k, v in [x.split("=", 1) for x in cols[8].split(";") if "=" in x]}
            gene_id = None
            for key in ("ID", "locus_tag", "gene", "Name"):
                val = attrs.get(key, "")
                if val.startswith("YALI1_"):
                    gene_id = val
                    break
            
            if not gene_id: continue

            start, end = int(cols[3]), int(cols[4])
            if gene_id in genes:
                g = genes[gene_id]
                genes[gene_id] = GeneInfo(gene_id, cols[0], min(g.start, start), max(g.end, end), cols[6])
            else:
                genes[gene_id] = GeneInfo(gene_id, cols[0], start, end, cols[6])
    return genes


# =========================
# Core Logic
# =========================

def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]

def gc_content(seq: str) -> float:
    return (seq.count("G") + seq.count("C")) / len(seq) if seq else 0.0

# --- NEW: Doench 2014 Scoring ---
def calculate_doench_score(seq_30bp: str) -> float:
    seq = seq_30bp.upper()
    if len(seq) != 30: return 50.0 
    score = 0.59763615
    proto = seq[4:24]; gc = proto.count('G') + proto.count('C')
    score += -0.2026259 if gc < 10 else 0
    score += -0.1665835 if gc > 13 else 0
    weights = {('A',2):-0.04558,('C',2):-0.09094,('C',5):-0.05169,('T',5):-0.0597,('A',6):-0.06,('C',6):-0.02053,('G',6):0.0573,('A',10):-0.0072,('C',11):0.0295,('A',12):0.013,('C',13):-0.03784,('G',14):-0.01266,('A',15):0.0611,('C',15):-0.04518,('A',16):-0.0935,('C',16):0.0609,('G',16):-0.08655,('A',18):0.0534,('C',18):-0.05818,('G',18):-0.02908,('T',18):-0.05597,('G',19):0.0454,('G',20):-0.0759,('T',20):0.0649,('C',21):0.041,('T',21):-0.04217,('A',22):0.005,('C',22):-0.03666,('G',22):0.0601,('G',23):-0.0102,('C',24):0.0368,('T',24):-0.05458,('C',27):0.0854,('G',27):-0.06074,('A',28):0.0954,('C',28):0.0334}
    for i, n in enumerate(seq):
        if (n, i) in weights: score += weights[(n, i)]
    return int((1/(1+math.exp(-score*4)))*100)

# --- NEW: Selenium Robot ---
def get_chopchop_guide(sequence: str, gene_label: Optional[str] = None) -> Tuple[Optional[str], float]:
    """Query CHOPCHOP on the web using Selenium.

    - Sends the provided DNA sequence in FASTA mode.
    - Selects the Y. lipolytica W29 genome.
    - Waits for the results table.
    - Saves the full table as CSV (if gene_label is provided).
    - Saves a PNG screenshot of the results page (to visually inspect green bars).
    - Returns (20nt protospacer, CHOPCHOP score) for the top-ranked guide.
    """
    if not HAS_SELENIUM:
        return None, 0.0

    print("--> Launching CHOPCHOP Robot (Invisible)...")

    chrome_options = Options()
    chrome_options.add_argument("--headless")
    chrome_options.add_argument("--no-sandbox")
    chrome_options.add_argument("--disable-dev-shm-usage")
    chrome_options.add_argument("--log-level=3")

    service = Service(ChromeDriverManager().install())
    driver = webdriver.Chrome(service=service, options=chrome_options)

    try:
        # Open CHOPCHOP main page
        driver.get("https://chopchop.cbu.uib.no/")
        wait = WebDriverWait(driver, 20)

        # --- Paste sequence into FASTA input ---
        wait.until(EC.element_to_be_clickable((By.ID, "fasta"))).click()
        input_box = wait.until(EC.visibility_of_element_located((By.ID, "fastaInput")))
        input_box.clear()
        input_box.send_keys(sequence)

        # --- Select Y. lipolytica W29 genome ---
        # This uses the same genome ID we tested manually in the browser
        driver.execute_script("$('#genomeSelect').selectpicker('val', 'Ylipolytica_W29');")

        # --- Submit the job ---
        submit_btn = driver.find_element(By.ID, "searchRequest")
        driver.execute_script("arguments[0].click();", submit_btn)

        # --- Wait for the results table to appear ---
        rows = WebDriverWait(driver, 60).until(
            EC.presence_of_all_elements_located((By.CSS_SELECTOR, "tbody tr"))
        )

        # ============================
        # 1) Export full guide table as CSV
        # ============================
        try:
            header_cells = driver.find_elements(By.CSS_SELECTOR, "table thead tr th")
            if header_cells:
                headers = [h.text.strip() or f"col{i+1}" for i, h in enumerate(header_cells)]
            else:
                first_cols = rows[0].find_elements(By.TAG_NAME, "td")
                headers = [f"col{i+1}" for i in range(len(first_cols))]

            table_data = []
            for r in rows:
                cols2 = r.find_elements(By.TAG_NAME, "td")
                table_data.append([c.text.strip() for c in cols2])

            if gene_label:
                csv_name = f"{gene_label}_chopchop.csv"
                with open(csv_name, "w", newline="") as csvfile:
                    writer = csv.writer(csvfile)
                    writer.writerow(headers)
                    writer.writerows(table_data)
                print(f"    [Robot] Saved CHOPCHOP table as {csv_name}")
        except Exception as e:
            print(f"    [Robot] Could not export CHOPCHOP table: {e}")

        # ============================
        # 2) Save a PNG screenshot of the results page
        #    (top-of-page view with colored bars + rank-1 hit)
        # ============================
        try:
            # Make the window reasonably large for a nicer capture
            driver.set_window_size(1400, 1000)

            # Go to the very top of the page so the view matches what you see
            # when you open the results in a browser (summary plot + top rows)
            driver.execute_script("window.scrollTo(0, 0);")

            # Give the browser a moment to re-render
            time.sleep(1.0)

            png_name = f"{gene_label}_chopchop.png" if gene_label else "chopchop_results.png"

            # Capture the full browser window (including colored score bars
            # and the first-ranked guide row)
            driver.save_screenshot(png_name)
            print(f"    [Robot] Saved CHOPCHOP screenshot as {png_name}")
        except Exception as e:
            print(f"    [Robot] Could not save screenshot: {e}")

        # ============================
        # 3) Extract the top-ranked guide from row 1
        # ============================
        cols = rows[0].find_elements(By.TAG_NAME, "td")
        raw_seq = cols[1].text.strip().upper()  # usually 23 bp = 20-mer + NGG
        raw_score = cols[-1].text.strip()

        try:
            score_val = float(raw_score)
        except Exception:
            score_val = 0.0

        # CHOPCHOP usually reports 20-mer+NGG (23 nt). We only keep the 20-mer.
        if len(raw_seq) == 23:
            final_guide = raw_seq[:20]
        else:
            final_guide = raw_seq

        print(f"    [Robot] Found guide: {final_guide} (Score: {score_val})")
        return final_guide, score_val

    except Exception as e:
        print(f"    [Robot] Failed: {e}")
        return None, 0.0

    finally:
        driver.quit()

from typing import Tuple

def find_sgrna_in_orf(genome: Dict[str, str], gene: GeneInfo, window_size: int = 200) -> Tuple[Optional[SgRNA], str]:
    chrom_seq = genome[gene.chrom]

    # 1. PREPARE SEARCH WINDOW AROUND THE 5' THIRD OF THE ORF
    window_half = window_size // 2
    orf_len = gene.end - gene.start + 1

    # Five-prime end depends on strand
    if gene.strand == '+':
        # 5' end is at gene.start; move ~30% into the ORF
        five_prime_center = gene.start + int(orf_len * 0.3)
    else:
        # 5' end is at gene.end on the reverse strand
        five_prime_center = gene.end - int(orf_len * 0.3)

    # Clamp to chromosome bounds (five_prime_center is 1-based)
    five_prime_center = max(1, min(len(chrom_seq), five_prime_center))

    # Convert to 0-based indices for slicing
    center_idx = five_prime_center - 1
    search_start = max(0, center_idx - window_half)
    search_end = min(len(chrom_seq), center_idx + window_half)
    search_seq = chrom_seq[search_start:search_end]
    
    # 2. TRY CHOPCHOP ROBOT
    guide_seq, robot_score = get_chopchop_guide(search_seq, gene.gene_id)
    
    if guide_seq:
        # Verify against local genome to get coordinates
        idx_fwd = chrom_seq.find(guide_seq)
        orf_start_0 = gene.start - 1
        orf_end_0 = gene.end  # one past the last index in 0-based slicing

        if idx_fwd != -1:
            # Enforce: inside ORF and at least 50 bp away from 5' end on plus strand
            if (
                orf_start_0 <= idx_fwd and
                idx_fwd + 20 <= orf_end_0 and
                idx_fwd >= orf_start_0 + 50 and
                chrom_seq[idx_fwd + 20: idx_fwd + 23].endswith("GG")
            ):
                cut_pos = idx_fwd + 18  # SpCas9 cut 3 bp upstream of PAM
                return SgRNA(
                    guide_seq,
                    chrom_seq[idx_fwd + 20: idx_fwd + 23],
                    gene.chrom,
                    cut_pos,
                    "+",
                    robot_score,
                    "CHOPCHOP-Web",
                ), search_seq

        # Try reverse complement mapping
        rc = revcomp(guide_seq)
        idx_rev = chrom_seq.find(rc)
        if idx_rev != -1:
            # Enforce: inside ORF and at least 50 bp away from 5' end on minus strand
            # ORF spans [orf_start_0, orf_end_0-1] in 0-based indices.
            # The 5' end on the minus strand corresponds to the top 50 bp near gene.end.
            first50_threshold = gene.end - 50  # 0-based index where "safe zone" begins
            if (
                orf_start_0 <= idx_rev and
                idx_rev + 20 <= orf_end_0 and
                idx_rev + 20 <= first50_threshold and
                idx_rev >= 3 and
                chrom_seq[idx_rev - 3: idx_rev].startswith("CC")
            ):
                cut_pos = idx_rev + 4  # your previous minus-strand cut position
                return SgRNA(
                    guide_seq,
                    "NGG",
                    gene.chrom,
                    cut_pos,
                    "-",
                    robot_score,
                    "CHOPCHOP-Web",
                ), search_seq

        print("    [Robot] Guide violates ORF/5'-50bp constraints. Switching to local calculation...")

    # 3. FALLBACK: LOCAL SEARCH (Doench 2014)
    print("--> Running Local Doench 2014...")
    if gene.strand == '+':
        orf_seq = chrom_seq[gene.start - 1 : gene.end]
        abs_start = gene.start - 1
        strand = '+'
    else:
        orf_seq = revcomp(chrom_seq[gene.start - 1 : gene.end])
        abs_start = gene.start - 1
        strand = '-'

    if len(orf_seq) < 23:
        return None, search_seq
    
    # Center window on the 5' third of the ORF (in ORF orientation)
    half = window_size // 2
    center = int(len(orf_seq) * 0.3)
    start_idx = max(0, center - half)
    end_idx = min(len(orf_seq), start_idx + window_size)
    search_region = orf_seq[start_idx:end_idx]
    
    candidates: List[Tuple[float, SgRNA]] = []
    for i in range(len(search_region) - 23):
        j = start_idx + i

        # Skip guides in the first 50 bp of the ORF to avoid cutting too close to the start
        if j < 50:
            continue

        protospacer = orf_seq[j:j+20]
        pam = orf_seq[j+20:j+23]
        
        if pam[1:] != "GG":
            continue
        if "TTTT" in protospacer:
            continue
        
        # Calculate Doench 2014 score (need 30 bp context)
        if strand == '+':
            ctx_start = abs_start + j - 4
            ctx_end = abs_start + j + 26
            ctx = chrom_seq[max(0, ctx_start):ctx_end]
        else:
            if j >= 4 and (j + 26) <= len(orf_seq):
                ctx = orf_seq[j-4:j+26]
            else:
                ctx = ""
            
        score = calculate_doench_score(str(ctx)) if len(ctx) == 30 else 50
        
        if gene.strand == '+':
            cut_pos = abs_start + j + 18
        else:
            cut_pos = gene.start + (len(orf_seq) - (j + 20 + 3)) + 3
        
        candidates.append(
            (score, SgRNA(protospacer, pam, gene.chrom, cut_pos, strand, score, "Local-Doench"))
        )

    if not candidates:
        return None, search_seq
    candidates.sort(key=lambda x: x[0], reverse=True)
    return candidates[0][1], search_seq

def extract_homology_arms(genome: Dict[str, str], gene: GeneInfo, arm_len: int) -> Tuple[str, str]:
    chrom_seq = genome[gene.chrom]
    if gene.strand == '+':
        up = chrom_seq[max(0, gene.start - 1 - arm_len) : gene.start - 1]
        down = chrom_seq[gene.end : gene.end + arm_len]
    else:
        up = revcomp(chrom_seq[gene.end : gene.end + arm_len])
        down = revcomp(chrom_seq[max(0, gene.start - 1 - arm_len) : gene.start - 1])
    return up, down


# =========================
# Primer Design + Math
# =========================

def find_best_primer_with_pos(sequence: str, direction: str) -> Tuple[str, int]:
    """
    Returns (primer_seq, start_index_in_sequence).
    """
    seq_to_scan = sequence.upper()
    
    # 1. Scan for ideal primer
    for i in range(0, len(seq_to_scan) - 18):
        for length in range(18, 25): 
            if i + length > len(seq_to_scan): break
            cand = seq_to_scan[i : i+length]
            gc = gc_content(cand)
            
            if 0.4 <= gc <= 0.6 and "TTTT" not in cand and "AAAA" not in cand:
                final_seq = cand if direction == 'fw' else revcomp(cand)
                return final_seq, i
    
    # 2. Fallback
    fallback = seq_to_scan[:20]
    final_seq = fallback if direction == 'fw' else revcomp(fallback)
    return final_seq, 0

def _build_complete_ko(genome: Dict[str, str], gene: GeneInfo, sgrna: SgRNA,
                       search_window: str, arm_len: int) -> KnockoutDesign:
    up, down = extract_homology_arms(genome, gene, arm_len)
    chrom_seq = genome[gene.chrom]

    genomic_start_idx = gene.start - 1
    genomic_end_idx = gene.end
    gene_len = genomic_end_idx - genomic_start_idx

    search_window_len = 200
    buffer = 10

    p_left_end = max(0, genomic_start_idx - arm_len - buffer)
    p_left_start = max(0, p_left_end - search_window_len)
    left_search_seq = chrom_seq[p_left_start : p_left_end]

    p_right_start = min(len(chrom_seq), genomic_end_idx + arm_len + buffer)
    p_right_end = min(len(chrom_seq), p_right_start + search_window_len)
    right_search_seq = chrom_seq[p_right_start : p_right_end]

    fw_seq, fw_rel_pos = find_best_primer_with_pos(left_search_seq, 'fw')
    rv_seq, rv_rel_pos = find_best_primer_with_pos(right_search_seq, 'rv')

    fw_genomic_start = p_left_start + fw_rel_pos
    rv_genomic_end = p_right_start + rv_rel_pos + len(rv_seq)

    band_unedited = rv_genomic_end - fw_genomic_start
    band_ko = band_unedited - gene_len

    fragment_seq = GA_LEFT + sgrna.protospacer.upper() + TRACR_SCAFFOLD + TER_RPR1 + up + down + GA_RIGHT

    primers = [
        PrimerInfo("KO_VERIFY_FWD", fw_seq, fw_genomic_start, len(fw_seq)),
        PrimerInfo("KO_VERIFY_REV", rv_seq, rv_genomic_end, len(rv_seq)),
    ]

    return KnockoutDesign(
        gene=gene,
        sgrna=sgrna,
        upstream_arm=up,
        downstream_arm=down,
        fragment_seq=fragment_seq,
        primers=primers,
        band_size_unedited=band_unedited,
        band_size_ko=band_ko,
        search_window_seq=search_window,
        mode="complete_KO",
        stop_insert="",
    )


def _build_premature_stop(genome: Dict[str, str], gene: GeneInfo, sgrna: SgRNA,
                          search_window: str, arm_len: int = 162) -> KnockoutDesign:
    """
    Inserts TGATGATGA (TGAx3) at the nearest in-frame codon boundary to the
    Cas9 cut site.  Short HDR arms (~arm_len bp each) flank the insertion.
    The stop codons are always written in ORF 5'->3' orientation; for minus-strand
    genes the arms are reverse-complemented accordingly so the cassette reads
    correctly.
    """
    chrom_seq = genome[gene.chrom]
    cut_pos = sgrna.cut_pos  # 0-based genomic

    if gene.strand == '+':
        # ORF-relative position of the cut (0-based, from ATG)
        orf_rel_cut = cut_pos - (gene.start - 1)
        frame_offset = orf_rel_cut % 3
        # Snap to the codon boundary at or just upstream of the cut
        codon_boundary = cut_pos - frame_offset  # 0-based genomic

        left_arm  = chrom_seq[max(0, codon_boundary - arm_len) : codon_boundary]
        right_arm = chrom_seq[codon_boundary : min(len(chrom_seq), codon_boundary + arm_len)]
        stop_insert = STOP_INSERT  # TGATGATGA on + strand = TGA TGA TGA in frame

        # Primers just outside the HDR arm boundaries
        ls_start = max(0, codon_boundary - arm_len - 200)
        ls_seq   = chrom_seq[ls_start : max(0, codon_boundary - arm_len)]
        rs_start = min(len(chrom_seq), codon_boundary + arm_len)
        rs_seq   = chrom_seq[rs_start : min(len(chrom_seq), rs_start + 200)]

        fw_seq, fw_rel = find_best_primer_with_pos(ls_seq, 'fw')
        rv_seq, rv_rel = find_best_primer_with_pos(rs_seq, 'rv')
        fw_abs = ls_start + fw_rel
        rv_abs = rs_start + rv_rel + len(rv_seq)

    else:
        # On the minus strand the ORF reads from gene.end toward gene.start.
        # ORF position 0 (A of ATG) is at genomic 0-based index gene.end-1.
        orf_rel_cut    = (gene.end - 1) - cut_pos
        frame_offset   = orf_rel_cut % 3
        codon_bnd_orf  = orf_rel_cut - frame_offset          # ORF-relative codon start
        codon_boundary = (gene.end - 1) - codon_bnd_orf      # 0-based genomic

        # Arms in ORF (minus-strand) orientation so the cassette reads 5'->3'
        # "left"  in ORF = genomic region to the right  of codon_boundary
        # "right" in ORF = genomic region to the left of codon_boundary
        left_arm  = revcomp(chrom_seq[codon_boundary : min(len(chrom_seq), codon_boundary + arm_len)])
        right_arm = revcomp(chrom_seq[max(0, codon_boundary - arm_len) : codon_boundary])
        stop_insert = STOP_INSERT  # TGA TGA TGA in minus-strand ORF orientation

        # Primers in ORF orientation just outside the arm boundaries
        ls_gstart = min(len(chrom_seq), codon_boundary + arm_len)
        ls_seq    = revcomp(chrom_seq[ls_gstart : min(len(chrom_seq), ls_gstart + 200)])
        rs_gend   = max(0, codon_boundary - arm_len)
        rs_seq    = revcomp(chrom_seq[max(0, rs_gend - 200) : rs_gend])

        fw_seq, fw_rel = find_best_primer_with_pos(ls_seq, 'fw')
        rv_seq, rv_rel = find_best_primer_with_pos(rs_seq, 'rv')
        # Approximate genomic anchors for band-size math
        fw_abs = ls_gstart
        rv_abs = rs_gend

    band_unedited = abs(rv_abs - fw_abs)
    band_stop     = band_unedited + len(stop_insert)  # +9 bp

    fragment_seq = (GA_LEFT + sgrna.protospacer.upper() + TRACR_SCAFFOLD +
                    TER_RPR1 + left_arm + stop_insert + right_arm + GA_RIGHT)

    primers = [
        PrimerInfo("STOP_VERIFY_FWD", fw_seq, fw_abs, len(fw_seq)),
        PrimerInfo("STOP_VERIFY_REV", rv_seq, rv_abs, len(rv_seq)),
    ]

    return KnockoutDesign(
        gene=gene,
        sgrna=sgrna,
        upstream_arm=left_arm,
        downstream_arm=right_arm,
        fragment_seq=fragment_seq,
        primers=primers,
        band_size_unedited=band_unedited,
        band_size_ko=band_stop,
        search_window_seq=search_window,
        mode="premature_stop",
        stop_insert=stop_insert,
    )


def design_knockout(genome: Dict[str, str], gene: GeneInfo, arm_len: int = 162) -> KnockoutDesign:
    sgrna, search_window = find_sgrna_in_orf(genome, gene)
    if not sgrna:
        raise ValueError(f"No suitable sgRNA found for {gene.gene_id}")

    orf_len = gene.end - gene.start + 1

    if orf_len < 500:
        print(f"  ORF length {orf_len} bp < 500 bp  ->  Complete ORF Knockout")
        return _build_complete_ko(genome, gene, sgrna, search_window, arm_len)
    else:
        print(f"  ORF length {orf_len} bp >= 500 bp  ->  Premature Stop Codon Insertion")
        return _build_premature_stop(genome, gene, sgrna, search_window)


# =========================
# Output Generators
# =========================

def write_design_report(design: KnockoutDesign, out_path: str) -> None:
    with open(out_path, "w") as f:
        sg = design.sgrna
        mode_label = ("Complete ORF Knockout" if design.mode == "complete_KO"
                      else "Premature Stop Insertion")
        f.write(f"=== TuneYALI {mode_label}: {design.gene.gene_id} ===\n\n")

        f.write(f"[Target Details]\n")
        f.write(f"Gene ID:    {design.gene.gene_id}\n")
        f.write(f"ORF Length: {design.gene.end - design.gene.start + 1} bp\n")
        f.write(f"Strategy:   {mode_label}\n")
        f.write(f"Method:     {sg.method} (Score: {sg.score})\n")
        f.write(f"Cut Pos:    {sg.cut_pos} ({sg.strand})\n")
        f.write(f"Protospacer:{sg.protospacer}\n\n")

        fwd_oligo = "TTCGATTCCGGGTCGGCGCAGGTTG" + sg.protospacer + "GTTTTA"
        rev_oligo = "GCTCTAAAAC" + revcomp(sg.protospacer) + "CAACCTGCGCCGACCCGGAAT"
        f.write(f"[gRNA Cloning Oligos]\nFwd: {fwd_oligo}\nRev: {rev_oligo}\n\n")

        if design.mode == "premature_stop":
            f.write(f"[Premature Stop + Frameshift Design]\n")
            f.write(f"Insert: {design.stop_insert}  (TGA = in-frame stop codon; +C = net +4 bp -> +1 frameshift)\n")
            f.write(f"Dual security: (1) in-frame TGA stop snapped to the nearest codon boundary\n")
            f.write(f"upstream of the Cas9 cut site; (2) the extra +1 bp frameshifts any read-through,\n")
            f.write(f"preventing production of a functional protein downstream.\n")
            f.write(f"HDR Left Arm   ({len(design.upstream_arm):3d} bp): ...{design.upstream_arm[-20:]}\n")
            f.write(f"Stop+FS Insert ({len(design.stop_insert):3d} bp):    {design.stop_insert}\n")
            f.write(f"HDR Right Arm  ({len(design.downstream_arm):3d} bp): {design.downstream_arm[:20]}...\n")
            f.write(f"NOTE: Edited vs unedited PCR bands differ by only 4 bp -- confirm by Sanger sequencing.\n\n")

        f.write(f"[CHOPCHOP 200 bp window (~5' third of ORF)]\n")
        f.write("Paste this sequence into CHOPCHOP (FASTA input) to verify guides manually.\n")
        f.write(f"{design.search_window_seq}\n\n")

        f.write(f"[Donor Fragment]\n>KO_{design.gene.gene_id}_Donor\n{design.fragment_seq}\n\n")

        f.write("[Verification Primers]\n")
        if design.mode == "complete_KO":
            f.write("Primers are outside homology arms (out-out PCR).\n")
        else:
            f.write("Primers flank the stop-codon insertion site within the ORF.\n")
        for p in design.primers:
            f.write(f"{p.name}: {p.seq} (Len: {p.length})\n")

        f.write(f"\n[Expected PCR Bands]\n")
        f.write(f"Unedited/Parental: ~{design.band_size_unedited} bp\n")
        if design.mode == "complete_KO":
            f.write(f"Successful KO:     ~{design.band_size_ko} bp\n")
        else:
            f.write(f"Stop+Frameshift:   ~{design.band_size_ko} bp  (+4 bp; confirm by Sanger sequencing)\n")


def write_genbank(design: KnockoutDesign, gb_path: str) -> None:
    record = SeqRecord(
        Seq(design.fragment_seq),
        id=f"KO_{design.gene.gene_id}_donor",
        name=f"KO_{design.gene.gene_id}",
        description=f"TuneYALI KO {design.gene.gene_id}. Check Primers: Unedited~{design.band_size_unedited}bp, KO~{design.band_size_ko}bp."
    )
    today = datetime.today().strftime("%d-%b-%Y").upper()
    record.annotations["molecule_type"] = "DNA"
    record.annotations["topology"] = "linear"
    record.annotations["data_file_division"] = "UNC"
    record.annotations["date"] = today
    record.annotations["accessions"] = [f"KO_{design.gene.gene_id}_DONOR"]
    record.annotations["source"] = "synthetic DNA construct"
    record.annotations["organism"] = "synthetic construct"
    record.annotations["comment"] = "Designed with TuneYALI / KOYALI."

    spacer_len = len(design.sgrna.protospacer)
    if design.mode == "complete_KO":
        modules = [
            (len(GA_LEFT),               "misc_feature", "GA_left",                    "#808080"),
            (spacer_len,                 "misc_feature", f"sgRNA_{design.gene.gene_id}","#FF0000"),
            (len(TRACR_SCAFFOLD),        "misc_feature", "tracrRNA_scaffold",           "#0000FF"),
            (len(TER_RPR1),              "terminator",   "TerRPR1",                     "#800080"),
            (len(design.upstream_arm),   "misc_recomb",  f"UP_{design.gene.gene_id}",   "#008000"),
            (len(design.downstream_arm), "misc_recomb",  f"DOWN_{design.gene.gene_id}", "#006400"),
            (len(GA_RIGHT),              "misc_feature", "GA_right",                    "#808080"),
        ]
    else:
        modules = [
            (len(GA_LEFT),               "misc_feature", "GA_left",                         "#808080"),
            (spacer_len,                 "misc_feature", f"sgRNA_{design.gene.gene_id}",     "#FF0000"),
            (len(TRACR_SCAFFOLD),        "misc_feature", "tracrRNA_scaffold",                "#0000FF"),
            (len(TER_RPR1),              "terminator",   "TerRPR1",                          "#800080"),
            (len(design.upstream_arm),   "misc_recomb",  f"HDR_left_{design.gene.gene_id}",  "#008000"),
            (len(design.stop_insert),    "misc_feature", "TGA_stop+frameshift",               "#FF8C00"),
            (len(design.downstream_arm), "misc_recomb",  f"HDR_right_{design.gene.gene_id}", "#006400"),
            (len(GA_RIGHT),              "misc_feature", "GA_right",                         "#808080"),
        ]

    pos = 0
    for length, f_type, label, color in modules:
        feature = SeqFeature(
            FeatureLocation(pos, pos + length),
            type=f_type,
            qualifiers={
                "label": [label],
                "ApEinfo_fwdcolor": [color], 
                "ApEinfo_revcolor": [color],
                "note": [f"TuneYALI Module: {label}"]
            },
        )
        record.features.append(feature)
        pos += length

    SeqIO.write(record, gb_path, "genbank")


# =========================
# Main
# =========================

def main():
    parser = argparse.ArgumentParser(description="EpisomalKOYALI cassette designer")
    parser.add_argument("--gene_id", required=True, help="Gene ID (e.g. YALI1_B12345g)")
    parser.add_argument("--genome", default="W29_genome.fasta", help="Genome FASTA")
    parser.add_argument("--gff", default="W29_annotation.gff", help="Annotation GFF")
    parser.add_argument("--out", default=None, help="Output Base Name")
    args = parser.parse_args()

    ensure_reference_files(args.genome, args.gff)
    genome = load_genome_fasta(args.genome)
    genes = load_annotation_gff(args.gff)

    if args.gene_id not in genes:
        raise KeyError(f"Gene {args.gene_id} not found in GFF.")

    print(f"Designing KO for {args.gene_id}...")
    design = design_knockout(genome, genes[args.gene_id])
    
    base = args.out or f"{args.gene_id}_cassette"
    if base.endswith(".txt"): base = base[:-4]

    write_design_report(design, f"{base}.txt")
    write_genbank(design, f"{base}.gb")

    print(f"Design Complete for {args.gene_id}")
    print(f" - Strategy:      {design.mode}")
    print(f" - ORF Length:    {design.gene.end - design.gene.start + 1} bp")
    print(f" - Method:        {design.sgrna.method}")
    print(f" - Score:         {design.sgrna.score}/100")
    print(f" - Unedited Band: ~{design.band_size_unedited} bp")
    if design.mode == "complete_KO":
        print(f" - KO Band:       ~{design.band_size_ko} bp")
    else:
        print(f" - Stop Band:     ~{design.band_size_ko} bp  (+4 bp, confirm by sequencing)")
        print(f" - Stop+FS Insert:{design.stop_insert}  (TGA stop + +1 frameshift)")
    print(f" - Report:        {base}.txt")

if __name__ == "__main__":
    main()