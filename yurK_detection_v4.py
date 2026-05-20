#!/usr/bin/env python3
"""
yurk_disruption_scan_v7.py

Detects disruption of the yurK locus across large genome collections.
Checks left and right flanks of the gene (excluding attB). 
If distance between flanks == expected original gene length, it is intact.
Otherwise, categorizes based on gap size (prophage insertion vs standard disruption).
Tracks full deletion vs partial degradation using the full gene sequence.

Outputs are split into 'raw_data' and 'summary_results' folders.
Raw data is zipped at the end and placed INSIDE the summary_results folder.
"""

import os
import subprocess
import shutil
from pathlib import Path
import pandas as pd
from concurrent.futures import ProcessPoolExecutor, as_completed
import multiprocessing

# ─────────────────────────────────────────────
# USER CONFIGURATION
# ─────────────────────────────────────────────

# FASTAs for the left and right halves of the gene (excluding attB)
YURK_LEFT_FLANK_FASTA  = "/users/bip23aj/Experiments/yurK_detection_code/yurK_left.fasta"
YURK_RIGHT_FLANK_FASTA = "/users/bip23aj/Experiments/yurK_detection_code/yurK_right.fasta"
YURK_FULL_FASTA        = "/users/bip23aj/Experiments/yurK_detection_code/yurK_full.fa"

GENOME_FOLDER = "/mnt/parscratch/users/bip23aj/genomes/26kgenomes"
BASE_OUTDIR   = "/mnt/parscratch/users/bip23aj/yurK_output"

# Output split logic
RAW_OUTDIR     = Path(BASE_OUTDIR) / "raw_data"
SUMMARY_OUTDIR = Path(BASE_OUTDIR) / "summary_results"
DB_FOLDER      = RAW_OUTDIR / "blast_dbs"

# Classification thresholds
EXPECTED_GAP_BP        = 10     # Replace with the exact length of the original sequence between your two flanks
GAP_TOLERANCE_BP       = 50     # Allowed +/- variance in BLAST boundaries for an "intact" gene
PROPHAGE_MIN_BP        = 10000  # Minimum size to be considered a prophage insertion

FLANK_MIN_PIDENT       = 85.0
FLANK_MIN_QCOV         = 70.0

# Degradation tracking thresholds
FULL_GENE_MIN_PIDENT   = 85.0
FULL_GENE_MIN_LEN      = 100    # Minimum bp match to consider the gene "partially degraded" rather than "deleted"

# Performance (HPC configured)
MAX_WORKERS           = min(16, max(1, multiprocessing.cpu_count() - 1))
BLAST_THREADS_PER_JOB = 1
SKIP_EXISTING         = True

BLAST_OUTFMT = "6 qseqid sseqid pident length qcovhsp bitscore evalue sstart send"


# ─────────────────────────────────────────────
# CORE UTILITIES
# ─────────────────────────────────────────────

def run_cmd(cmd_list, capture_output=True):
    try:
        proc = subprocess.run(cmd_list, check=True,
                              capture_output=capture_output, text=True)
        return proc.stdout if capture_output else ""
    except subprocess.CalledProcessError as e:
        print(f"ERROR running: {' '.join(cmd_list)}")
        if e.stderr:
            print("STDERR:", e.stderr)
        raise

def make_blast_db(genome_fasta, db_folder):
    genome_fasta = Path(genome_fasta)
    db_base = Path(db_folder) / genome_fasta.stem
    db_base.parent.mkdir(parents=True, exist_ok=True)
    expected_file = db_base.with_suffix(".nsq")
    if SKIP_EXISTING and expected_file.exists():
        return str(db_base)
    cmd = ["makeblastdb", "-in", str(genome_fasta), "-dbtype", "nucl",
           "-parse_seqids", "-out", str(db_base)]
    run_cmd(cmd)
    return str(db_base)

def run_blastn(query_fasta, db_base, label, out_folder):
    out_folder = Path(out_folder)
    out_folder.mkdir(parents=True, exist_ok=True)
    genome_name = Path(db_base).stem
    out_file = out_folder / f"{label}_vs_{genome_name}.tsv"

    if SKIP_EXISTING and out_file.exists() and out_file.stat().st_size > 0:
        return str(out_file)

    cmd = [
        "blastn",
        "-query",  str(query_fasta),
        "-db",     str(db_base),
        "-outfmt", BLAST_OUTFMT,
        "-out",    str(out_file),
        "-perc_identity",  str(FLANK_MIN_PIDENT),
        "-num_threads",    str(BLAST_THREADS_PER_JOB),
    ]
    run_cmd(cmd)
    return str(out_file)


# ─────────────────────────────────────────────
# PER-GENOME WORKER
# ─────────────────────────────────────────────

def process_genome(genome_path):
    genome_path = Path(genome_path)
    name = genome_path.stem
    results = {}
    try:
        db_base  = make_blast_db(genome_path, DB_FOLDER)
        blast_out = RAW_OUTDIR / "blast_results"
        results["left"]  = run_blastn(YURK_LEFT_FLANK_FASTA,  db_base, "left_flank",  blast_out)
        results["right"] = run_blastn(YURK_RIGHT_FLANK_FASTA, db_base, "right_flank", blast_out)
        results["full"]  = run_blastn(YURK_FULL_FASTA,        db_base, "yurk_full",   blast_out)
        return (name, results, None)
    except Exception as e:
        return (name, results, str(e))


# ─────────────────────────────────────────────
# SUMMARISATION
# ─────────────────────────────────────────────

def load_blast_tsv(filepath):
    p = Path(filepath) if filepath else None
    if not p or not p.exists() or p.stat().st_size == 0:
        return None
    cols = ["qseqid","sseqid","pident","length","qcovhsp",
            "bitscore","evalue","sstart","send"]
    try:
        return pd.read_csv(p, sep="\t", header=None, names=cols, comment="#")
    except Exception:
        return None

def best_flank_hit(df, genome_name="unknown"):
    if df is None or df.empty:
        return None
    
    filtered = df[(df["pident"]  >= FLANK_MIN_PIDENT) &
                  (df["qcovhsp"] >= FLANK_MIN_QCOV)]
    if filtered.empty:
        return None
    
    # Flag if multiple strong hits exist
    strong_hits = filtered[filtered["bitscore"] >= 
                            filtered["bitscore"].max() * 0.8]
    if len(strong_hits) > 1:
        print(f"[WARNING] {genome_name}: multiple strong hits for flank. Check for duplication.")
        return None
    
    return filtered.sort_values("bitscore", ascending=False).iloc[0]

def check_full_gene_presence(df):
    """
    Checks if there are any significant matches to the full gene, 
    even if the query coverage is too low to be considered an intact flank.
    """
    if df is None or df.empty:
        return False
    
    filtered = df[(df["pident"] >= FULL_GENE_MIN_PIDENT) & 
                  (df["length"] >= FULL_GENE_MIN_LEN)]
    
    return not filtered.empty

def classify_genome(left_hit, right_hit, full_df):
    result = {
        "status": None, "gap_bp": None, "same_contig": None,
        "left_contig": None, "right_contig": None,
        "insert_start": None, "insert_end":  None,
    }

    has_left  = left_hit  is not None
    has_right = right_hit is not None

    if not has_left and not has_right:
        has_any_full = check_full_gene_presence(full_df)
        result["status"] = "partially_degraded" if has_any_full else "deleted"
        return result

    if has_left != has_right:
        # One boundary is intact, but the other is completely missing
        result["status"] = "partially_degraded"
        return result

    lc = left_hit["sseqid"]
    rc = right_hit["sseqid"]
    result["left_contig"]  = lc
    result["right_contig"] = rc

    if lc != rc:
        result["status"]      = "disrupted_split_contig"
        result["same_contig"] = False
        return result

    result["same_contig"] = True
    
    # Strand-agnostic coordinate calculation
    left_coords = [int(left_hit["sstart"]), int(left_hit["send"])]
    right_coords = [int(right_hit["sstart"]), int(right_hit["send"])]
    
    all_coords = sorted(left_coords + right_coords)
    
    # The inserted gap is strictly between the inner edges of the two flanks
    inner_start = all_coords[1]
    inner_end   = all_coords[2]
    
    result["insert_start"] = inner_start + 1
    result["insert_end"]   = inner_end - 1
    
    gap = max(0, inner_end - inner_start - 1)
    result["gap_bp"] = gap

    # Biological classification logic
    if abs(gap - EXPECTED_GAP_BP) <= GAP_TOLERANCE_BP:
        result["status"] = "intact"
    elif gap >= PROPHAGE_MIN_BP:
        result["status"] = "prophage"
    else:
        result["status"] = "disrupted_other"

    return result


def summarise_all(blast_results_map):
    rows = []
    for genome_name, file_paths in blast_results_map.items():
        left_df  = load_blast_tsv(file_paths.get("left",  ""))
        right_df = load_blast_tsv(file_paths.get("right", ""))
        full_df  = load_blast_tsv(file_paths.get("full",  ""))

        left_hit  = best_flank_hit(left_df, genome_name)
        right_hit = best_flank_hit(right_df, genome_name)

        c = classify_genome(left_hit, right_hit, full_df)

        rows.append({
            "Genome":       genome_name,
            "Status":       c["status"],
            "Gap_bp":       c["gap_bp"],
            "Same_contig":  c["same_contig"],
            "Left_contig":  c["left_contig"],
            "Right_contig": c["right_contig"],
            "Insert_start": c["insert_start"],
            "Insert_end":   c["insert_end"],
            "Left_pident":  float(left_hit["pident"])  if left_hit  is not None else None,
            "Right_pident": float(right_hit["pident"]) if right_hit is not None else None,
        })

    return pd.DataFrame(rows)


# ─────────────────────
# INSERTION EXTRACTION
# ─────────────────────

def find_genome_fasta(genome_name, genome_folder):
    for ext in [".fasta", ".fna", ".fa"]:
        p = Path(genome_folder) / f"{genome_name}{ext}"
        if p.exists():
            return p
    return None

def extract_insertions(summary_df, genome_folder, raw_outdir, summary_outdir):
    insertion_dir   = Path(raw_outdir) / "individual_prophage_fastas"
    insertion_dir.mkdir(exist_ok=True)
    
    combined_fasta  = Path(summary_outdir) / "all_prophages.fasta"
    metadata_out    = Path(summary_outdir) / "extraction_metadata.csv"

    prophage_genomes = summary_df[
        (summary_df["Status"] == "prophage") &
        (summary_df["Same_contig"] == True)
    ].copy()

    print(f"\n[extract] Prophage insertions to extract: {len(prophage_genomes)}")

    metadata_rows = []

    with open(combined_fasta, "w") as out_fh:
        for _, row in prophage_genomes.iterrows():
            genome_fasta = find_genome_fasta(row["Genome"], genome_folder)
            if genome_fasta is None:
                metadata_rows.append(_meta_row(row, status="fasta_not_found", fasta_path=None))
                continue

            fai = Path(str(genome_fasta) + ".fai")
            if not fai.exists():
                try:
                    run_cmd(["samtools", "faidx", str(genome_fasta)])
                except Exception as e:
                    metadata_rows.append(_meta_row(row, status="index_failed", fasta_path=None))
                    continue

            start  = int(row["Insert_start"])
            end    = int(row["Insert_end"])
            contig = row["Left_contig"]

            if end <= start:
                metadata_rows.append(_meta_row(row, status="bad_coordinates", fasta_path=None))
                continue

            region = f"{contig}:{start}-{end}"
            prophage_name = f"prophage-{row['Genome']}"
            out_single = insertion_dir / f"{prophage_name}.fasta"

            try:
                seq_raw = run_cmd(["samtools", "faidx", str(genome_fasta), region])
                if not seq_raw.strip():
                    raise ValueError("Empty sequence returned")

                lines  = seq_raw.strip().split("\n")
                header = f">{prophage_name} | gap_length={int(row['Gap_bp'])}bp | coords={contig}:{start}-{end}"
                sequence = "\n".join(lines[1:])
                fasta_entry = f"{header}\n{sequence}\n"

                out_single.write_text(fasta_entry)
                out_fh.write(fasta_entry)

                metadata_rows.append(_meta_row(row, status="extracted", fasta_path=str(out_single)))

            except Exception as e:
                metadata_rows.append(_meta_row(row, status=f"extraction_failed:{e}", fasta_path=None))

    meta_df = pd.DataFrame(metadata_rows)
    meta_df.to_csv(metadata_out, index=False)
    
    n_ok = (meta_df["Extraction_status"] == "extracted").sum() if not meta_df.empty else 0
    print(f"[extract] Successfully extracted: {n_ok} prophages")
    return str(combined_fasta)

def _meta_row(row, status, fasta_path):
    return {
        "Genome":            row["Genome"],
        "Status":            row["Status"],
        "Extraction_status": status,
        "Fasta_path":        fasta_path,
    }


# ─────────────────────────────────────────────
# LIST GENERATION
# ─────────────────────────────────────────────

def write_genome_lists(summary_df, summary_outdir):
    lists = {
        "prophage_strains.txt":       summary_df[summary_df["Status"] == "prophage"]["Genome"],
        "disrupted_other.txt":        summary_df[summary_df["Status"] == "disrupted_other"]["Genome"],
        "intact_genomes.txt":         summary_df[summary_df["Status"] == "intact"]["Genome"],
        "deleted_strains.txt":        summary_df[summary_df["Status"] == "deleted"]["Genome"],
        "partially_degraded.txt":     summary_df[summary_df["Status"] == "partially_degraded"]["Genome"],
    }

    for fname, series in lists.items():
        out = Path(summary_outdir) / fname
        series.to_csv(out, index=False, header=False)
        print(f"[lists] {fname}: {len(series)} genomes -> {out}")


# ─────────────────────────────────────────────
# MAIN
# ─────────────────────────────────────────────

def main():
    print("═" * 55)
    print("  Gene Disruption / Prophage Scan")
    print("═" * 55)

    # Create distinct directories
    os.makedirs(RAW_OUTDIR, exist_ok=True)
    os.makedirs(SUMMARY_OUTDIR, exist_ok=True)
    os.makedirs(DB_FOLDER, exist_ok=True)
    os.makedirs(RAW_OUTDIR / "blast_results", exist_ok=True)

    print(f"[main] Raw data saving to: {RAW_OUTDIR}")
    print(f"[main] Summaries saving to: {SUMMARY_OUTDIR}\n")

    genome_paths = (list(Path(GENOME_FOLDER).glob("*.fna"))   +
                    list(Path(GENOME_FOLDER).glob("*.fa"))    +
                    list(Path(GENOME_FOLDER).glob("*.fasta")))

    if not genome_paths:
        print("[main] No genome FASTAs found.")
        return

    print(f"[main] Found {len(genome_paths):,} genomes. Starting parallel BLAST...\n")

    blast_results = {}
    with ProcessPoolExecutor(max_workers=MAX_WORKERS) as exe:
        futures = {exe.submit(process_genome, str(gp)): gp for gp in genome_paths}
        for fut in as_completed(futures):
            try:
                genome_name, file_paths, error = fut.result()
                blast_results[genome_name] = file_paths
            except Exception:
                pass

    print("\n[main] Classifying status per genome...")
    summary_df = summarise_all(blast_results)

    # Save summary CSV to the summary folder
    raw_out = Path(SUMMARY_OUTDIR) / "gene_status_summary.csv"
    summary_df.to_csv(raw_out, index=False)
    print(f"\n[main] Full summary saved to: {raw_out}")

    print("\n[main] Status breakdown:")
    print(summary_df["Status"].value_counts().to_string())

    print("\n[main] Writing genome lists...")
    write_genome_lists(summary_df, SUMMARY_OUTDIR)

    n_prophage = (summary_df["Status"] == "prophage").sum()
    if n_prophage > 0:
        # Pass both directories to the extraction function
        extract_insertions(summary_df, GENOME_FOLDER, RAW_OUTDIR, SUMMARY_OUTDIR)
    else:
        print("\n[main] No prophages found to extract.")

    # --- NEW: Zip the raw_data folder into the summary_results folder ---
    print("\n[main] Zipping raw data folder for easier download...")
    zip_target = str(Path(SUMMARY_OUTDIR) / "raw_data_archive")
    shutil.make_archive(zip_target, 'zip', str(RAW_OUTDIR))
    print(f"[main] Raw data zipped to: {zip_target}.zip")

    print("\n[main] Done. All high-level results are in the 'summary_results' folder.")

if __name__ == "__main__":
    main()