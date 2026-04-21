# EpisomalKOYALI

Automated design of CRISPR/Cas9 + HDR cassettes for *Yarrowia lipolytica* W29/CLIB89, delivered on an episomal plasmid.

**Reference genome/annotation:** RefSeq GCF\_001761485.1 (auto-downloaded on first run if missing)

---

## Design strategy

The script automatically selects the editing strategy based on ORF length:

| ORF length | Strategy | What the cassette does |
|---|---|---|
| < 500 bp | **Complete ORF knockout** | HDR arms flank the entire ORF (start → stop). After HDR the full coding sequence is deleted. Out–out primers confirm deletion by band-size shift. |
| ≥ 500 bp | **Premature stop + frameshift** | Inserts `TGAC` at the nearest in-frame codon boundary upstream of the Cas9 cut. `TGA` = in-frame stop codon; `+C` = net +4 bp (+1 frameshift) so any read-through is immediately frameshifted. Confirmed by Sanger sequencing (only +4 bp shift). |

**Cassette structure (both modes):**

```
GA_LEFT ── sgRNA(20nt) ── tracrRNA scaffold ── TerRPR1 ── [ HDR arms ] ── GA_RIGHT
```

For complete KO the arms are `UP_arm + DOWN_arm` (flanking the whole ORF).  
For premature stop the arms are `HDR_left + TGAC + HDR_right` (flanking the insertion site within the ORF).

**sgRNA selection:** CHOPCHOP web (Selenium, headless Chrome) targeting the 5′ third of the ORF, with local Doench 2014 scoring as fallback. Guides within 50 bp of the start codon are skipped.

---

## Files

| File | Purpose |
|---|---|
| `Episomalkoyali.py` | Main design script (single gene) |
| `batch_koyali.py` | Batch runner for gene lists + optional homology arm cross-check |
| `W29_genome.fasta` | W29 genome (auto-downloaded if absent) |
| `W29_annotation.gff` | W29 annotation (auto-downloaded if absent) |

---

## Outputs (per gene)

| File | Contents |
|---|---|
| `<base>.txt` | Full design report: strategy, sgRNA, cloning oligos, HDR arm sequences, verification primers, expected PCR bands, CHOPCHOP window |
| `<base>.gb` | Annotated GenBank of the cassette (open in SnapGene / Benchling) |

---

## Installation

Requires **Chrome** installed on your machine (used by Selenium for CHOPCHOP).

### Create environment and install dependencies

**Windows:**
```powershell
conda create -n episomalkoyali -y python=3.11
conda activate episomalkoyali
pip install biopython requests selenium webdriver-manager
```

**macOS / Linux:**
```bash
conda create -n episomalkoyali -y python=3.11
conda activate episomalkoyali
pip install biopython requests selenium webdriver-manager
```

**Optional — Excel gene list input (batch only):**
```bash
pip install pandas openpyxl
```

**Sanity check:**
```bash
python -c "import Bio, requests, selenium; print('OK')"
```

---

## Usage

### Single gene

```bash
python Episomalkoyali.py --gene_id YALI1_A06396g
```

With a custom output name:
```bash
python Episomalkoyali.py --gene_id YALI1_A06396g --out my_output
```

Custom reference files:
```bash
python Episomalkoyali.py --gene_id YALI1_A06396g --genome W29_genome.fasta --gff W29_annotation.gff
```

**Arguments:**

| Argument | Default | Description |
|---|---|---|
| `--gene_id` | *(required)* | YALI1 locus tag (e.g. `YALI1_A06396g`) |
| `--genome` | `W29_genome.fasta` | Genome FASTA |
| `--gff` | `W29_annotation.gff` | Annotation GFF |
| `--out` | `<gene_id>_cassette` | Output base name |

---

### Batch run

**Minimal — GUI folder picker for output:**
```bash
python batch_koyali.py --input genes.txt
```

**No GUI — specify output folder explicitly:**
```bash
python batch_koyali.py --input genes.txt --no_gui --outdir results/
```

**With homology arm cross-check against a second strain:**
```bash
python batch_koyali.py --input genes.txt --no_gui --outdir results/ --ref_genome other_strain.fasta
```

**With Excel input:**
```bash
python batch_koyali.py --input genes.xlsx --column gene_id --no_gui --outdir results/
```

**Real-world example — GUI folder picker for output (a dialog will open to choose where files are saved):**
```powershell
python batch_koyali.py `
  --input "C:\Users\zhayu\OneDrive - Danmarks Tekniske Universitet\Yarrowia Food\Library\tuneyali_input.txt" `
  --ref_genome "C:\Users\zhayu\OneDrive - Danmarks Tekniske Universitet\Yarrowia Food\Genome\ST4835.fasta"
```

**Real-world example — designated output folder (fully headless, no dialog):**
```powershell
python batch_koyali.py `
  --input "C:\Users\zhayu\OneDrive - Danmarks Tekniske Universitet\Yarrowia Food\Library\tuneyali_input.txt" `
  --ref_genome "C:\Users\zhayu\OneDrive - Danmarks Tekniske Universitet\Yarrowia Food\Genome\ST4835.fasta" `
  --no_gui `
  --outdir "C:\Users\zhayu\OneDrive - Danmarks Tekniske Universitet\Yarrowia Food\KOYALI_results"
```

**`genes.txt` format** — one ID per line, `#` for comments:
```
# knockout targets
YALI1_A06396g
YALI1_A08901g
```

**Batch arguments:**

| Argument | Default | Description |
|---|---|---|
| `--input` | *(required)* | Gene list (`.txt` or `.xlsx/.xls`) |
| `--outdir` | *(GUI picker)* | Output directory (required with `--no_gui`) |
| `--genome` | `W29_genome.fasta` | Genome FASTA |
| `--gff` | `W29_annotation.gff` | Annotation GFF |
| `--arm_len` | `162` | Homology arm length (bp) |
| `--ref_genome` | *(none)* | Second-strain FASTA for HA exact-match check |
| `--ha_preview_hits` | `3` | Hit locations to show per arm in HA CSV |
| `--column` | `gene_id` | Column name for Excel input |
| `--sheet` | *(first sheet)* | Sheet name for Excel input |

**Batch outputs (timestamped):**

| File | Contents |
|---|---|
| `batch_log_<stamp>.csv` | Per-gene: OK/FAIL, strategy, ORF length, sgRNA method/score, protospacer, stop insert, band sizes |
| `ha_match_summary_<stamp>.csv` | Per-gene: whether each homology arm was found (exact match, both strands) in the reference genome, hit count and locations |

---

## Troubleshooting

**CHOPCHOP automation fails**  
Selenium requires Chrome. If the robot fails (network timeout, page change), the script automatically falls back to local Doench 2014 scoring. No manual action needed.

**"Gene not found in GFF"**  
Check the locus tag format: `YALI1_XXXXXXg` (coding genes end in `g`). Non-coding features (e.g. `r`, `t`) may not have enough ORF context for a valid sgRNA.

**ORF too short for sgRNA**  
Genes under ~70 bp cannot accommodate a guide (needs 20 nt protospacer + 50 bp 5′ buffer). These will fail with `No suitable sgRNA found`.

**Gel/PNG outputs missing**  
Gel simulation and cassette-map PNG were removed from this version. The `.txt` report and `.gb` GenBank file are the primary outputs.
