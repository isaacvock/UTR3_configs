# `SnakeVerse` Configuration Suite for 3' UTR MPRA Raw Reprocessing

This directory (`MPRAs/analyses/data_curation/data/configs/`) provides ready-to-validate **`SnakeVerse` (`schema_version: 2`)** configurations covering **all 11 raw-FASTQ runs across 6 direct-amplicon, degenerate-library, and fragment-span 3' UTR MPRA studies**:

1. **Litterman et al. 2019** (*Genome Research*, PMID `31152051`) — `litterman2019_tcell_fastutr`
2. **Fu et al. 2024 (`MapUTR`)** (*Nature Communications*, PMID `38637555`) — `fu2024_maputr_gse232571` & `fu2024_maputr_gse232572`
3. **Rabani et al. 2017 (`UTR-seq`)** (*Molecular Cell*, PMID `29225039`) — `rabani2017_utrseq`
4. **Seo et al. 2023** (*Cell*, PMID `37413987`) — `seo2023_rna_stability`, `seo2023_polysome`, `seo2023_nuc_cyto`, & `seo2023_mutagenesis`
5. **Yartseva et al. 2017 (`RESA` & `RESA-bisulfite`)** (*Nature Methods*, PMID `28024160`) — `yartseva2017_resa_targeted` & `yartseva2017_resa_bisulfite`
6. **Zhu, Gao, Liu et al. 2026 (Chemically Modified mRNA 3' UTR Screen)** (*bioRxiv*, DOI `10.64898/2026.12.15.774430`) — `zhu2026_chemmod_mrna`

For full experimental background and modeling recommendations across all 10 evaluated 3' UTR MPRA studies, see [3UTR_MPRA_Processing_and_SnakeVerse_Feasibility_Report.md](../../../../3UTR_MPRA_Processing_and_SnakeVerse_Feasibility_Report.md).

---

## 1. Directory Layout & Deployment Quickstart

The structure of `data/configs/` mirrors `SnakeVerse`'s `config/` directory one-for-one (`config.yaml`, `runs/`, `samples/`, `references/`, `tools/`):

```text
data/configs/
├── README.md
├── config.yaml                          # Active run pointer (switched via ngsflow.py activate-run)
├── runs/                                # 11 complete v2 run configs (oligo_amplicon recipe)
├── samples/                             # 11 sample sheets with verified SRR IDs, ENA & Zenodo paths
├── references/                          # 8 custom oligo/amplicon FASTA reference configs
└── tools/                               # Shared v2 tool configs (bowtie2, hisat3n, umi_tools, ...)
```

### Deploying Into a `SnakeVerse` Workspace

Requires `SnakeVerse` with the `oligo_amplicon` recipe and `modules.oligo_counts` module:

```bash
# 1. Create a run workspace (either clone SnakeVerse directly or deploy via Snakedeploy)
mkdir -p mpra_snakeverse_workspace/data/references mpra_snakeverse_workspace/data/fastq
cd mpra_snakeverse_workspace

# Option A: Point directly at your local SnakeVerse checkout
cp -r /path/to/SnakeVerse/config ./config
ln -s /path/to/SnakeVerse/workflow ./workflow

# 2. Overlay these MPRA configurations into config/ (preserves config/bin/ngsflow.py & config/_catalog/)
cp -r /path/to/Polished_Workflows/TranscriptML/MPRAs/analyses/data_curation/data/configs/{config.yaml,runs,samples,references,tools} ./config/

# 3. Activate, inspect, validate, dry-run, and execute any of the 10 runs
python config/bin/ngsflow.py activate-run litterman2019_tcell_fastutr
python config/bin/ngsflow.py explain
python config/bin/ngsflow.py explain oligos
python config/bin/ngsflow.py validate

snakemake --configfile config/config.yaml --use-conda --cores 16 --dry-run
snakemake --configfile config/config.yaml --use-conda --cores 16
```

### Overview of All 11 Configured Runs

| Run Name (`activate-run`) | Study | Public Raw Accession | Samples / Runs | Read Layout | Aligner | `oligo_counts` Mode & UMI Policy | Primary Output Matrix (`results/<run>/counts/oligo_counts/`) |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `litterman2019_tcell_fastutr` | Litterman 2019 | SRA `PRJNA516474` (`SRP181610`) | 6 `SRR` runs | SE50 (`single`) | `bowtie2` (`--norc`) | `contig`, `forward`, 6-nt hexamer (`umi: unique`), `min_mapq: 10` | `construct_counts.tsv` (clones) + `construct_read_counts.tsv` (reads) |
| `fu2024_maputr_gse232571` | Fu 2024 (`MapUTR` gnomAD + motif) | GEO `GSE232571` / `PRJNA972741` | 65 `SRR` runs | PE150 (`paired`) | `bowtie2` (`--fr`) | `contig`, `reverse`, 15-nt UMI (`directional`), `min_mapq: 1`, `max_edit_distance: 0` | `construct_counts.tsv` (UMI molecules) + `construct_read_counts.tsv` |
| `fu2024_maputr_gse232572` | Fu 2024 (`MapUTR` COSMIC) | GEO `GSE232572` / `PRJNA972740` | 18 `SRR` runs | PE150 (`paired`) | `bowtie2` (`--fr`) | `contig`, `reverse`, 15-nt UMI (`directional`), `min_mapq: 1`, `max_edit_distance: 0` | `construct_counts.tsv` (UMI molecules) + `construct_read_counts.tsv` |
| `rabani2017_utrseq` | Rabani 2017 (`UTR-seq`) | GEO `GSE106677` / `PRJNA417597` | 71 `SRR` runs | SE100 / SE160 | `bowtie2` | `contig`, `unstranded`, no UMI (spike-in normalized), `min_mapq: 10` | `construct_counts.tsv` (90k oligos + spike-ins) |
| `seo2023_rna_stability` | Seo 2023 (RNA/DNA) | Zenodo `10.5281/zenodo.6777910` | 9 `.fq.gz` files | Single `.fq.gz`* | `bowtie2` (`--local`) | `contig`, `min_mapq: 20`, `min_aligned_length: 145`, `max_edit_distance: 2` | `construct_counts.tsv` (91,101 tile+BC oligos) |
| `seo2023_polysome` | Seo 2023 (Polysome 5-fraction) | Zenodo `10.5281/zenodo.6717932` | 15 `.fq.gz` files | Single `.fq.gz`* | `bowtie2` (`--local`) | `contig`, `min_mapq: 20`, `min_aligned_length: 145`, `max_edit_distance: 2` | `construct_counts.tsv` (91,101 tile+BC oligos) |
| `seo2023_nuc_cyto` | Seo 2023 (Nuc/Cyto + WC/DNA) | Zenodo `10.5281/zenodo.7773943` | 16 PE samples (32 files) | Paired (`_1`/`_2`) | `bowtie2` (`--local`, concordant) | `contig`, `min_mapq: 20`, `min_aligned_length: 80`, `max_edit_distance: 2` | `construct_counts.tsv` (91,101 tile+BC oligos) |
| `seo2023_mutagenesis` | Seo 2023 (Secondary mutagenesis) | Zenodo `10.5281/zenodo.6696870` | 7 `.fq.gz` files | Single `.fq.gz`* | `bowtie2` | `contig`, `min_mapq: 1`, `min_aligned_length: 130`, `max_edit_distance: 0` | `construct_counts.tsv` (mutagenesis oligos) |
| `yartseva2017_resa_targeted` | Yartseva 2017 (`RESA` WT + L430) | SRA `PRJNA345638` (`SRP090954`) | 9 `SRR` runs (+2 CLIP) | PE (`paired`) | `bowtie2` (concordant) | `fragment_span`, `unstranded`, `56 <= L <= 129`, no UMI | `fragment_span_counts.tsv.gz` + `construct_counts.tsv` |
| `yartseva2017_resa_bisulfite` | Yartseva 2017 (`RESA-bisulfite`) | SRA `PRJNA345638` (`SRP090954`) | 6 samples (12 `SRR` lanes) | PE (`paired`) | `hisat3n` (`base_change: "C,T"`) | `fragment_span`, `unstranded`, `56 <= L <= 129`, no UMI | `fragment_span_counts.tsv.gz` + `bam/raw/{sample}.bam` |
| `zhu2026_chemmod_mrna` | Zhu & Gao 2026 (Chem-mod mRNA) | ENA/SRA `PRJNA1447740` (`SRP715583`) | 13 PE150 runs (1 IVT + 12 cell) | PE150 (`paired`) | `bowtie2` (`--fr`) | `contig`, `forward`, 16-nt R2 UMI (`directional`), `min_mapq: 10`, `max_edit_distance: 5` | `construct_counts.tsv` (UMI molecules) + `construct_read_counts.tsv` |

*\*See Section 2.4 for the mandatory 10-second header check on single-file Zenodo `.fq.gz` downloads (`6777910`, `6717932`, `6696870`).*

---

## 2. Dataset-by-Dataset Pre-Run Setup & Assumptions

### Universal Pre-Flight Check for All SRA Runs (3-Segment SRA Spot Check)
`SnakeVerse`'s `sra_download.smk` runs `fasterq-dump --split-files` and deliberately aborts if an SRA archive emits a 3rd technical barcode file (`*_3.fastq`). Before launching a full multi-sample SRA download, test one `SRR` per BioProject with 100 spots:
```bash
fasterq-dump SRR8477314 --split-files -X 100 -O /tmp/sra_check && ls -lh /tmp/sra_check/SRR8477314*
```

---

### 2.1 Litterman et al. 2019 — `litterman2019_tcell_fastutr`

- **Verified Accession:** NCBI BioProject **`PRJNA516474`** (SRA Study **`SRP181610`**, runs `SRR8477313`–`SRR8477318`; *note: do not confuse with `SRP180210`*).
- **Step 1 — Build `data/references/litterman2019_oligos_70nt.fa`:**
  1. Download the Open Access PMC supplemental archive for **`PMC6581050`** (direct `genome.cshlp.org` links often block automated clients) and extract `Supplemental_Table_1.xlsx` (15,489 resting-Th2 GCLiPP peak 70-nt sequences; also cached in this workspace at `TranscriptML_Exploration/Data/MPRAs/2019_Litterman_RBPs/published_construct_counts_gc.csv`).
  2. Export unique 70-nt DNA sequences (`A/C/G/T`) to `data/references/litterman2019_oligos_70nt.fa` using `Peakname` as the FASTA ID (note: 7 exact duplicate 70-nt sequences exist across the 15,489 rows — collapse exact sequence duplicates before `bowtie2-build` so shared sequences do not receive `MAPQ = 0`!).
  3. *Recommended:* Append any additional control/non-peak 70-mers from `PMC6581050` `Supplemental_Table_2..5.xlsx` (or `GSE94554` GCLiPP peak summits) so off-target pool members map to their true contigs rather than competing with the 15,489 peak sequences.
- **Step 2 — Spot-Check Read 1 5' Hexamer & Vector Offset (`Assumption 1`):**
  - `runs/litterman2019_tcell_fastutr.yaml` assumes the **6-nt random clonal hexamer** sits immediately at position 1 of the 50-nt single-end read (`umi_extraction`: `method: string`, `pattern: NNNNNN`) followed directly by the 70-nt 3' UTR insert (`strand_mode: forward`, `bowtie2 --norc`).
  - **Verify on 20 reads of `SRR8477314` before launching the full run:**
    - If `k > 0` constant vector bases precede the 6-nt hexamer (and/or `m > 0` constant restriction-site bases sit between the hexamer and the 70-nt insert), change `modules.umi_extraction` to:
      ```yaml
      umi_extraction:
        enabled: true
        method: regex
        read1:
          pattern: "^(?P<discard_1>[ACGTN]{k})(?P<umi_1>[ACGTN]{6})(?P<discard_2>[ACGTN]{m})"
          location: 5prime
          role: biological
      ```
    - If the sequencing primer reads from the 3' end (reverse complement of the 70-nt RNA sequence), remove `--norc` (or change to `--nofw`) in `modules.alignment.extra.align` and change `modules.oligo_counts.strand_mode` from `forward` to `reverse`.
- **Step 3 — Resolve the SRA `plus`/`minus` Metadata Discrepancy (`Assumption 2` — Critical Audit Finding!):**
  - In NCBI SRA `PRJNA516474`, the structured metadata fields (`sample_alias`, `sample_title`, and `library_name`) disagree with the free-text `experiment_title` on all four cDNA runs:
    - `SRR8477315`: `sample_alias = CD8 minus PI cDNA` (`library_name = CD8_minus`) vs `experiment_title = ... CD8 T cells plus PMA/Ionomycin cDNA`
    - `SRR8477316`: `sample_alias = CD8 plus PI cDNA` (`library_name = CD8_plus`) vs `experiment_title = ... CD8 T cells minus PMA/Ionomycin cDNA`
    - `SRR8477317`: `sample_alias = Th2 minus PI cDNA` (`library_name = Th2_minus`) vs `experiment_title = ... Th2 T cells plus PMA/Ionomycin cDNA`
    - `SRR8477318`: `sample_alias = Th2 plus PI cDNA` (`library_name = Th2_plus`) vs `experiment_title = ... Th2 T cells minus PMA/Ionomycin cDNA`
  - `samples/litterman2019_tcell_fastutr.tsv` follows `sample_alias` / `library_name`. Immediately after `SnakeVerse` finishes, compute `log2(SRR8477317 / SRR8477314)` and `log2(SRR8477318 / SRR8477314)` and correlate both against `Supplemental_Table_1.xlsx` (`steady_state_mRNA`, which is definitively **resting Th2 minus PMA/Ionomycin**). Whichever run achieves $r > 0.98$ settles the SRA label convention across both Th2 and CD8+ T cells!

---

### 2.2 Fu et al. 2024 (`MapUTR`) — `fu2024_maputr_gse232571` & `fu2024_maputr_gse232572`

- **Verified Accessions:** GEO SuperSeries **`GSE232573`** = SubSeries **`GSE232571`** (`PRJNA972741`, 65 PE150 runs: gnomAD `C1Sp1..3`, `C2Sp1..4` + motif controls `C3Sp1` in DNA, HEK293, HeLa) + SubSeries **`GSE232572`** (`PRJNA972740`, 18 PE150 runs: COSMIC cancer driver mutations `C4Sp1..3` in DNA and HeLa). *(Note: `PRJNA972739` contains 17 prime-editing bulk RNA-seq clones, not MPRA libraries.)*
- **Step 1 — Build Flank-Stripped ~164-nt Reference FASTAs:**
  1. Download `GSE232571_C*Sp*.fasta.gz` (for `fu2024_maputr_gse232571`) and `GSE232572_C4Sp*.fasta.gz` (for `fu2024_maputr_gse232572`) from NCBI GEO.
  2. **Strip the 18-nt 5' and 18-nt 3' constant subpool amplification/cloning flanks** (`seq[18:-18]`) from every 200-nt Twist oligo so only the ~158–164 nt tested human 3' UTR sequence remains, and prefix each FASTA header with its subpool ID (`>C1Sp1__<oligo_header>`, `>C2Sp3__<oligo_header>`, etc.):
     - `data/references/fu2024_gse232571_subpools_164nt.fa`
     - `data/references/fu2024_gse232572_subpools_164nt.fa`
  3. Collapse exact duplicate sequences within the same subpool (if any) and verify constant-flank removal by checking base entropy at positions `1..20` and `-20..-1`.
- **Key Protocol Assumptions Built Into the Configs:**
  1. **Read 1 50-nt Prefix & Antisense Orientation:** Per Fu et al. Methods, Read 1 (`150 nt`) begins with `15-nt UMI + 14-nt RT primer + 6-nt REC2 + 15-nt Subpool-R primer` (`50 nt` total) followed by `100 nt` of 3' UTR insert primed from the 3' end (`-` strand), while Read 2 (`150 nt`) reads `150 nt` of 3' UTR insert from the 5' end (`+` strand). `modules.umi_extraction` uses `^(?P<umi_1>[ACGTN]{15})(?P<discard_1>[ACGTN]{35})` and `oligo_counts` uses `strand_mode: reverse`. Spot-check 100 reads of `SRR24572635` first to confirm `strand_mode: reverse` matches the strand orientation of `GSE232571_C*Sp*.fasta.gz`.
  2. **Exact Allele Discrimination (`min_mapq: 1` + `max_edit_distance: 0`):** Reference and Alternative contigs differ by **1 single nucleotide** at position ~82. Because a 1-mismatch secondary hit exists for every SNV read pair, Bowtie2 assigns `MAPQ` values between `1` and `8` (`< 10`). Setting `min_mapq: 1` + `max_edit_distance: 0` retains every exact `NM(R1) + NM(R2) == 0` allele match while rejecting all sequencing-error cross-mappings and exact 0-mismatch multi-contig ties.
  3. **Co-Pooled HeLa NovaSeq Runs (Mandatory Downstream Normalization Rule!):** Seven HeLa runs in `GSE232571` (`*_PLUS_*`, e.g., `SRR24572631` = `C2Sp2 + C2Sp4`) and three HeLa runs in `GSE232572` (`*_mixed*`) co-sequenced two subpools in one lane. Because FASTA headers carry `<Subpool>__` prefixes, `SnakeVerse` demultiplexes them cleanly onto their respective contigs — **but downstream CPM / `MPRAnalyze` normalization MUST compute library depth within each subpool (`C1Sp1`, `C1Sp2`, ...) separately, never across the combined multi-subpool column sum!**
  4. *(Fast Alternative)*: Note that per-replicate UMI count tables for all subpools are also publicly available in `GSE232571_RAW.tar`, `GSE232572_RAW.tar`, and `https://github.com/gxiaolab/MapUTR/tree/main/data/UMI_counts` if you only want to benchmark 1–2 subpools from raw FASTQs.

---

### 2.3 Rabani et al. 2017 (`UTR-seq`) — `rabani2017_utrseq`

- **Verified Accession:** GEO **`GSE106677`** / BioProject **`PRJNA417597`** (`SRP124609`, all 71 single-end runs `SRR6268134`–`SRR6268204`: 65 embryo timecourse/uninjected runs + 6 oocyte control runs). *(Never use `GSE97278`, which is an unrelated mouse MEF dataset.)*
- **Step 1 — Build `data/references/rabani2017_utrseq_176nt_plus_spikeins.fa`:**
  1. Download `GSE106677_sequences.txt.gz` from NCBI GEO (90,001 rows × 176 nt = `33-nt 5' constant flank + 110-nt variable insert + 33-nt 3' constant flank`, including `EMPTY`).
  2. Export all 90,001 full 176-nt sequences **plus the exogenous UTR-seq spike-in control sequences** (from the Rabani et al. supplement / GEO SOFT metadata) into `data/references/rabani2017_utrseq_176nt_plus_spikeins.fa`. Keeping the 33-nt constant flanks in the alignment FASTA allows both HiSeq 2500 (SE100) and MiSeq (SE160–168) reads to align end-to-end without custom primer clipping; strip exact 0-based `seq[33:143]` (**110 nt**, asserting length 110!) only when exporting clean RNA sequences for `ReporterNet` / `LegNet`.
- **Step 2 — Pre-Run Orientation Check & Downstream Kinetic Guardrails:**
  - Spot-check 100 reads of `SRR6268135` (`embryo_Aplus_1h`) to verify whether reads are strictly sense (`+`) or antisense (`-`); once confirmed, you can tighten `modules.oligo_counts.strand_mode` from `unstranded` to `forward` or `reverse`.
  - **Spike-In Normalization Is Mandatory:** Total injected reporter mRNA decays substantially from 1 hpf to 10 hpf. Never normalize across timepoints by total library reads (CPM) without rescaling against the exogenous spike-in controls (or cross-checking against `GSE106677`'s official spike-in-normalized matrices).
  - **Exclude Oocytes from Embryo Fits:** Exclude the 6 `oocyte_*` samples (`SRR6268199`–`SRR6268204`) when fitting early maternal (`1–4 hpf`) and late post-ZGA (`4–10 hpf`) embryo decay rates.

---

### 2.4 Seo et al. 2023 (Pan-Viral & Mutagenesis MPRA) — `seo2023_*` (4 Runs)

- **Verified Accessions (Zenodo + GitHub, not on NCBI SRA):**
  - Reference & code repository: **`https://github.com/Jen2Seo/vertVirusMPRA`**
  - `seo2023_rna_stability`: **`10.5281/zenodo.6777910`** (9 `.fq.gz` files: `plasmid`, `DNA_rep1..4`, `RNA_rep1..4`)
  - `seo2023_polysome`: **`10.5281/zenodo.6717932`** (15 `.fq.gz` files: `Free`, `Mono`, `LP`, `MP`, `HP` × `rep1..3`)
  - `seo2023_nuc_cyto`: **`10.5281/zenodo.7773943`** (32 paired-end `sample_{D,WC,N,C}{1..4}_{1,2}.fq.gz` files — **essential to reprocess because processed Nuclear/Cytoplasmic counts are absent from GitHub!**)
  - `seo2023_mutagenesis`: **`10.5281/zenodo.6696870`** (7 `.fq.gz` files: `mut_plasmid`, `mut_DNA1..3`, `mut_RNA1..3`)
- **Step 1 — Prepare Reference FASTAs:**
  1. Clone `Jen2Seo/vertVirusMPRA` and gunzip `align codes/library_tiles.fa.gz` (containing all **91,101** `130-nt viral tile + linker + designed barcode` oligos) to `data/references/seo2023_library_tiles.fa`.
  2. For `seo2023_mutagenesis`, export the secondary mutagenesis oligo sequences (`tile + designed barcode`) from the *Cell* Supplementary Tables to `data/references/seo2023_mutagenesis_tiles.fa`.
- **Step 2 — Download Zenodo FASTQs & Checksum:**
  ```bash
  mkdir -p data/fastq/seo2023_rna_stability data/fastq/seo2023_polysome \
           data/fastq/seo2023_nuc_cyto data/fastq/seo2023_mutagenesis

  # Example: fetch all 32 Nuclear/Cytoplasmic paired-end FASTQs from Zenodo 7773943
  python - <<'PY'
  import json, subprocess, urllib.request
  from pathlib import Path

  records = {
      "6777910": "data/fastq/seo2023_rna_stability",
      "6717932": "data/fastq/seo2023_polysome",
      "7773943": "data/fastq/seo2023_nuc_cyto",
      "6696870": "data/fastq/seo2023_mutagenesis",
  }
  for rec_id, out_dir in records.items():
      Path(out_dir).mkdir(parents=True, exist_ok=True)
      meta = json.loads(urllib.request.urlopen(f"https://zenodo.org/api/records/{rec_id}").read())
      for f in meta["files"]:
          dest = Path(out_dir) / f["key"]
          print(f"{rec_id}: {dest} ({f['size']/1e9:.2f} GB) [{f['checksum']}]")
          # Uncomment to download with curl:
          # subprocess.run(["curl", "-L", "-C", "-", "-o", str(dest), f["links"]["self"]], check=True)
  PY
  ```
- **Step 3 — Mandatory 10-Second Layout Check on Single-File Zenodo Records (`6777910`, `6717932`, `6696870`):**
  - Zenodo `7773943` (`seo2023_nuc_cyto`) provides explicit `_1.fq.gz` and `_2.fq.gz` paired-end files and works as-is.
  - Zenodo `6777910`, `6717932`, and `6696870` provide **one `.fq.gz` file per sample** (`DNA_rep1.fq.gz`, `HP_rep1.fq.gz`, `mut_DNA1.fq.gz`). Before launching Snakemake on those three runs, run:
    ```bash
    zcat data/fastq/seo2023_rna_stability/DNA_rep1.fq.gz | head -n 8
    ```
    - **Case A (Pre-merged / single-end full-length amplicon reads >= 145 nt):** Run `seo2023_rna_stability`, `seo2023_polysome`, and `seo2023_mutagenesis` **as-is** (`min_aligned_length: 145` reproduces the authors' `process_cigars.mod.py` `M >= 145` chimera filter).
    - **Case B (Interleaved paired-end reads with alternating `/1` and `/2` records of ~100–150 nt):** De-interleave with `reformat.sh in=DNA_rep1.fq.gz out1=DNA_rep1_1.fq.gz out2=DNA_rep1_2.fq.gz` (BBMap) or `seqtk dropse` / `fastq_pair`, populate `fastq_1` and `fastq_2` in the sample TSV, and copy the paired-end `bowtie2` + `oligo_counts` block (`min_aligned_length: 80`, `no_mixed: true`, `no_discordant: true`) from `runs/seo2023_nuc_cyto.yaml`.
- **Downstream ML Formatting:** Strip the linker + designed barcode when building `TranscriptML` tensors so models see only the **130-nt viral 3' UTR tile** (`T -> U`), aggregate across the 3 designed barcodes per tile, and split CV folds strictly by **viral family or genus** (adjacent tiles overlap by 65 nt!).

---

### 2.5 Yartseva et al. 2017 (`RESA` & `RESA-bisulfite`) — `yartseva2017_resa_targeted` & `yartseva2017_resa_bisulfite`

- **Verified Accession:** NCBI BioProject **`PRJNA345638`** / SRA Study **`SRP090954`** (23 paired-end HiSeq 2000 runs `SRR4375093`–`SRR4375307`; *note: do not use `PRJNA348188`, which is an unrelated FAIRE-seq study*).
  - `yartseva2017_resa_targeted`: 9 targeted RESA runs (`Needle_input_r2`, `WT_64c_pA_B1..2`, `WT_8h_pA_B1..3`, `WT_8h_L430_pA_B1..3`; the 2 Ago2 RESA-CLIP runs `SRR4375299` and `SRR4375300` are included as optional commented lines).
  - `yartseva2017_resa_bisulfite`: 12 RESA-bisulfite (`Mut`) runs automatically merged across technical lanes (`.1` + `.2`) into 6 biological samples (`Mut_64c_B1..3` and `Mut_8h_B1..3`).
- **Step 1 — Build `data/references/yartseva2017_resa_434_utrs.fa`:**
  - Export the **434 maternally expressed zebrafish 3' UTR amplicons** (502,728 nt total, header format `>ENSDARG00000070452_tmem66`) from `https://data.giraldezlab.org` / `https://github.com/MTLeeLab/RESA` (or extract the 434 amplicon coordinates from `Zv9`/`danRer7` / `danRer11`) to `data/references/yartseva2017_resa_434_utrs.fa`.
- **Key Protocol Physics Built Into the Configs:**
  1. **Discrete Paired-End Physical Fragments (`mode: fragment_span`, `56 <= L <= 129`):** Because sonicated 3' UTR fragments are blunt-ligated between TruSeq adaptors prior to GFP 3' UTR overlap-extension PCR, fragments clone in **both `sense` (`+`) and `revcomp` (`-`) orientations**, and independent reporter mRNA molecules frequently share identical sonication endpoints (`mark_duplicates.enabled: false`!). `SnakeVerse` emits `fragment_span_counts.tsv.gz` with exact physical constructs (`ENSDARG..._gene:start-end:sense` and `:revcomp`), avoiding 1-nt sliding-window autocorrelation artifacts.
  2. **Single-Pass Unstranded `HISAT-3N` for `RESA-bisulfite`:** In `runs/yartseva2017_resa_bisulfite.yaml`, `modules.alignment` uses `tool: hisat3n` with `base_change: "C,T"`, `directional_mapping: false`, and `--no-spliced-alignment --no-mixed --no-discordant -X 250`. Because `directional_mapping: false` searches both 3-letter conversion strands simultaneously, `hisat-3n` aligns both `sense` (`C -> T`) and `revcomp` (`G -> A`) bisulfite-mutated fragments in a single pass (replacing the 4 separate converted TopHat runs in legacy `MTLeeLab/RESA/resa_map`).
  3. **Post-BAM Mutant Sequence Reconstruction (`RESA-bisulfite` Only):** `fragment_span_counts.tsv.gz` provides parent-span depth across `Mut_64c` and `Mut_8h`; to train `ReporterNet` / `LegNet` directly on individual bisulfite-mutated sequences, reconstruct each read pair's quality-reconciled `C->U` (`sense`) or `G->A` (`revcomp`) haplotype from `results/yartseva2017_resa_bisulfite/bam/raw/{sample}.bam` (requiring sufficient 64-cell read support per mutant haplotype) and split CV folds strictly by **`gene_id` / `amplicon_id`**.

---

### 2.6 Zhu, Gao, Liu et al. 2026 (Chemically Modified mRNA 3' UTR Screen) — `zhu2026_chemmod_mrna`

- **Verified Accession & Direct EBI ENA Download:**
  - **Preprint & Authors' Pipeline:** *bioRxiv* DOI `10.64898/2026.12.15.774430` (`https://github.com/YumGao/MPRA-QuantFlow`).
  - **INSDC Accession:** BioProject **`PRJNA1447740`** / SRA Study **`SRP715583`** (13 UMI-barcoded paired-end NovaSeq 6000 mRNA runs `SRR39473724`–`SRR39473736`: 1 IVT mRNA reference library `SRR39473736` + 12 cellular mRNA timecourse runs across `3h, 24h, 48h, 72h × 3 replicates`).
  - **Bypass NCBI BioProject Lag via EBI ENA:** Because NCBI's BioProject portal lags on indexing `PRJNA1447740`, download the 26 `.fastq.gz` files directly from **EBI ENA** into `data/fastq/zhu2026_chemmod_mrna/` (when `fastq_1` and `fastq_2` are populated in `samples/zhu2026_chemmod_mrna.tsv`, `SnakeVerse` uses them directly and skips `fasterq-dump`):
    ```bash
    mkdir -p data/fastq/zhu2026_chemmod_mrna
    curl -s "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA1447740&result=read_run&fields=run_accession,fastq_ftp,fastq_md5&format=tsv" \
      | awk -F'\t' 'NR>1 && $1 != "SRR39473737" {print $2}' \
      | tr ';' '\n' | sed 's|^|https://|' \
      | xargs -n 1 -P 4 wget -c -P data/fastq/zhu2026_chemmod_mrna/
    ```
  - **Why `SRR39473737` (`Plasmid DNA library input`) Is Excluded:** Empirical inspection of `SRR39473737` shows that plasmid DNA was amplified without the `AAGCAGTGGTATCAACGCAGAG` RT primer or 16-nt UMI and blunt-ligated in both orientations (`NGATCAATGTGTAATGATAG...` and `NGCCGTACGTACGCGGAACT...`). Mixing `SRR39473737` into a `umi_extraction` run would discard 100% of its reads, and `MPRA-QuantFlow` does not use plasmid counts for cellular mRNA decay fitting.
- **Empirically Verified Read Geometry (All 13 mRNA Runs `SRR39473724`–`SRR39473736`):**
  - **Read 1 (`150 nt`, sense `+`):** `54-nt` constant CDS + triple-stop leader (`ATGGACCGTCACCCTGCAGCCTGTGCTTCTGCTAGGATCAATGTGTAATGATAG`) followed by the 5' `96 nt` of the `120–140 nt` 3' UTR insert.
  - **Read 2 (`150 nt`, antisense `-`):** `22-nt` RT primer (`AAGCAGTGGTATCAACGCAGAG`) + `16-nt` random UMI + `22-nt` constant 3' anchor (`GACGCCGTACGTACGCGGAACT`, sense revcomp `AGTTCCGCGTACGTACGGCGTC`) followed by the reverse-complement 3' `90 nt` of the `120–140 nt` 3' UTR insert (`~56 nt` central mate overlap for a `130-nt` insert).
  - **Indel-Resilient Two-Stage Extraction in `runs/zhu2026_chemmod_mrna.yaml`:** `umi_tools extract` strips the 22-nt RT primer and extracts the 16-nt UMI on Read 2 (`^(?P<discard_1>[ACGTN]{22})(?P<umi_1>[ACGTN]{16})`), leaving the anchored 54-nt R1 leader and 22-nt R2 post-UMI anchor to `cutadapt` (`-g ^ATGGACCGTC... -G ^GACGCCGTAC... -e 0.15 --discard-untrimmed --pair-filter=any`) so 1–4 bp oligo synthesis indels inside the constant flanks never shift the 3' UTR boundary.
- **Step 1 — Pre-Run Empirical Reference FASTA Construction (`data/references/zhu2026_chemmod_cdhit98.fa`) & Contig-Count Guardrail:**
  1. Unlike Twist/Agilent oligo-pool MPRAs, this screen assays a **randomized/degenerate `120–140 nt` 3' UTR library** (~$8 \times 10^6$ molecules in the initial pool), so there is no fixed design FASTA — the reference FASTA must be constructed empirically before launching `SnakeVerse`.
  2. **CRITICAL BAM `@SQ` Header Scale Guardrail (`<= ~500,000` contigs):** Never dump millions of 1-read/1-UMI sequencing-error singletons from `SRR39473736` into `reference.fasta` (multi-million `@SQ` headers bloat every `samtools sort` spill file and `pysam` merge dictionary for sequences that have 0–2 cellular counts and cannot be fitted anyway). Because `MPRA-QuantFlow`'s half-life filter (`pipeline/filter.py`) requires **`>= 24` total cellular UMI counts** across `3h/24h/48h/72h` (`rep >= 2` across `>= 3` timepoints for `acceptable`, or `rep == 3` across all `4` timepoints for `highquality`), at most a few hundred thousand 3' UTRs are quantifiable in cells:
     - Strip the constant flanks + extract the 16-nt R2 UMI and overlap-merge `R1` + `revcomp(R2)` (`fastp --merge` / `pear` / `FLASH` / streaming Python overlap merger) on `SRR39473736` (`IVT_mRNA`) and the cellular libraries (or `SRR39473736` filtered by cellular presence), retaining exact `120–140 nt` `A/C/G/T` inserts.
     - Filter to candidate `120–140 nt` sequences supported by sufficient read/UMI depth (e.g., present in `SRR39473736` IVT library AND/OR accumulating `>= 5–10` distinct UMIs across the cellular pool so pre-clustering input has no single-read error tail), then cluster at **98% sequence identity** with `cd-hit-est -c 0.98 -n 10 -M 0 -T 16` (or `mmseqs easy-linclust --min-seq-id 0.98 -c 0.95`) to write **`data/references/zhu2026_chemmod_cdhit98.fa`** (targeting **~100,000–500,000** 98%-identity reference centroids, strictly `< 1,000,000` contigs).
- **Step 2 — Downstream Half-Life & Stability Computation (Matching `YumGao/MPRA-QuantFlow`):**
  1. Filter `results/zhu2026_chemmod_mrna/counts/oligo_counts/construct_counts.tsv` across the 12 `Cell_*` columns using `MPRA-QuantFlow`'s quality presets (`highquality` = `sum >= 24`, `3/3` non-zero reps at all `4` timepoints; `acceptable` = `sum >= 24`, `>= 2/3` non-zero reps at `>= 3` timepoints).
  2. Following `MPRA-QuantFlow` (`pipeline/normalize.py` + `pipeline/halflife.py`), normalize each cellular library to TPM/CPM across the reference set (`130 nt` nominal length), apply the authors' baseline bulk-pool decay factor $\text{TPM}_i(t) \cdot 0.5^{t / 10.0}$, and fit single-exponential decay $y_i(t) = y_{0,i} e^{-\alpha_i t}$ to obtain `alpha` ($\text{h}^{-1}$), relative `half_life` ($t_{1/2} = \ln(2)/\alpha_i$, hours), and $R^2$.
  3. **ML Regression Target Advice:** Because hyper-stabilizing 3' UTRs with $\alpha_i \to 0^+$ produce right-skewed or unbounded $t_{1/2} = \ln(2)/\alpha_i$, use the **bounded, continuous log-stability rate** (e.g., $-\alpha_i$ or the OLS slope of $\log_2(\text{TPM}_i(t) + \epsilon)$ vs time, alongside `half_life_h` and `r_squared`) as `stability` for `ReporterNet` / `LegNet`, convert `T -> U` in `sequence` (`120–140 nt`), and record whether the sequence belongs to the `highquality` (`sum24-rep3-t4`) or `acceptable` (`sum24-rep2-t3`) tier.
