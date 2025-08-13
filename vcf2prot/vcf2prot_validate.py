#!/usr/bin/env python3
import argparse
import os
import re
import csv
import subprocess
from typing import Dict, List, Tuple

# ---------- FASTA I/O ----------
def read_fasta(path: str) -> Dict[str, str]:
    seqs = {}
    with open(path) as f:
        hdr = None
        buf = []
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if hdr:
                    seqs[hdr] = "".join(buf)
                hdr = line[1:].split()[0]  # first token of header
                buf = []
            else:
                buf.append(line)
        if hdr:
            seqs[hdr] = "".join(buf)
    return seqs

def base_enst(id_str: str) -> str:
    """Return ENST base like ENST00000370298 from ENST00000370298 or ENST00000370298_1."""
    m = re.match(r'^(ENST\d+)', id_str)
    return m.group(1) if m else id_str.split('_')[0]

def index_personal_fasta_all_variants(fasta_dict: Dict[str, str]):
    """
    Build:
      - exact: id -> sequence
      - by_base: base ENST -> list of (id, seq) for ENST, ENST_1, ENST_2, ...
    """
    exact = {}
    by_base = {}
    for hdr, seq in fasta_dict.items():
        key = hdr.split()[0]
        exact[key] = seq
        b = base_enst(key)
        by_base.setdefault(b, []).append((key, seq))
    return exact, by_base

# ---------- BCSQ parsing ----------
def parse_info_bcsq_field(info_bcsq: str) -> List[dict]:
    """
    INFO/BCSQ looks like:
      Consequence|gene|transcript|biotype|strand|amino_acid_change|dna_change,
      Consequence|gene|transcript|...
    """
    items = []
    if not info_bcsq or info_bcsq == ".":
        return items
    for block in info_bcsq.split(","):
        parts = block.split("|")
        # need at least consequence, gene, transcript, biotype, strand, aa_change
        if len(parts) < 6:
            continue
        items.append({
            "consequence": parts[0],
            "gene": parts[1],
            "enst": parts[2],
            "aa_change": parts[5] if len(parts) >= 6 else ""
        })
    return items

aa_pat = re.compile(r'^(\d+)([A-Z\*])>(\d+)?([A-Z\*])$')

def parse_aa_change(s: str):
    """Parse '928P>928L' into (928, 'P', 'L')."""
    m = aa_pat.match(s)
    if not m:
        return None
    pos1, refAA, pos2, altAA = m.group(1), m.group(2), m.group(3), m.group(4)
    if pos2 and pos2 != pos1:
        return None
    return int(pos1), refAA, altAA

# ---------- Validation ----------
def validate_rows_from_tsv(tsv_path: str,
                           ref_fasta: str,
                           personal_fasta: str,
                           out_csv: str,
                           transcript_filter: str = None) -> None:
    ref = read_fasta(ref_fasta)
    per = read_fasta(personal_fasta)

    # reference: simple id->seq (headers are plain ENST in your setup)
    ref_by = {h.split()[0]: s for h, s in ref.items()}
    # personalized: support ENST_1, ENST_2, ...
    per_exact, per_by_base = index_personal_fasta_all_variants(per)

    rows_out: List[dict] = []

    with open(tsv_path) as f:
        for raw in f:
            raw = raw.rstrip("\n")
            if not raw:
                continue
            try:
                chrom, pos, ref_nt, alt_nt, sample, info_bcsq = raw.split("\t", 5)
            except ValueError:
                # line didn’t have 6 fields; skip
                continue

            # BCSQ can contain many entries; expand them
            for rec in parse_info_bcsq_field(info_bcsq):
                if transcript_filter and rec["enst"] != transcript_filter:
                    continue
                if rec["consequence"] != "missense":
                    continue
                parsed = parse_aa_change(rec["aa_change"])
                if not parsed:
                    continue
                aa_pos, aa_ref_expected, aa_alt_expected = parsed

                enst = rec["enst"]

                # reference lookup by ENST
                ref_seq = ref_by.get(enst)

                # personalized: try exact ENST, else any ENST_* variant
                per_candidates: List[Tuple[str, str]] = []
                if enst in per_exact:
                    per_candidates = [(enst, per_exact[enst])]
                else:
                    per_candidates = per_by_base.get(base_enst(enst), [])

                status = "FAIL"
                note = ""
                obs_ref = None
                obs_alt = None
                matched_ids: List[str] = []

                if not ref_seq:
                    status = "SKIP"
                    note = f"Ref sequence not found for {enst}"
                elif not per_candidates:
                    status = "SKIP"
                    note = f"Personalized sequence not found for {enst} (including ENST_* variants)"
                elif aa_pos < 1 or aa_pos > len(ref_seq):
                    status = "FAIL"
                    note = f"Position {aa_pos} out of bounds in reference (len={len(ref_seq)})"
                else:
                    obs_ref = ref_seq[aa_pos-1]
                    per_alt_obs = []
                    any_pass = False
                    for pid, pseq in per_candidates:
                        if aa_pos <= len(pseq):
                            alt_obs = pseq[aa_pos-1]
                            per_alt_obs.append(f"{pid}:{alt_obs}")
                            if (obs_ref == aa_ref_expected) and (alt_obs == aa_alt_expected):
                                any_pass = True
                                matched_ids.append(pid)
                    if any_pass:
                        status = "PASS"
                        note = ""
                        obs_alt = aa_alt_expected
                    else:
                        status = "FAIL"
                        obs_alt = None
                        note = (f"Expected {aa_ref_expected}->{aa_alt_expected} but observed "
                                f"{', '.join(per_alt_obs) if per_alt_obs else 'no AA (pos OOR in personalized)'}")

                rows_out.append({
                    "sample": sample,
                    "chrom": chrom,
                    "pos": pos,
                    "transcript": enst,
                    "gene": rec["gene"],
                    "consequence": rec["consequence"],
                    "aa_pos": aa_pos,
                    "expected_refAA": aa_ref_expected,
                    "expected_altAA": aa_alt_expected,
                    "refAA_in_refFA": obs_ref,
                    "altAA_in_personalFA": obs_alt,
                    "matched_personal_ids": ";".join(matched_ids) if matched_ids else "",
                    "status": status,
                    "note": note
                })

    os.makedirs(os.path.dirname(out_csv), exist_ok=True)
    with open(out_csv, "w", newline="") as out:
        fieldnames = [
            "sample","chrom","pos","transcript","gene","consequence",
            "aa_pos","expected_refAA","expected_altAA",
            "refAA_in_refFA","altAA_in_personalFA","matched_personal_ids",
            "status","note"
        ]
        w = csv.DictWriter(out, fieldnames=fieldnames)
        w.writeheader()
        for r in rows_out:
            w.writerow(r)

    print(f"[OK] Wrote report: {out_csv}  "
          f"(PASS={sum(r['status']=='PASS' for r in rows_out)}, "
          f"FAIL={sum(r['status']=='FAIL' for r in rows_out)}, "
          f"SKIP={sum(r['status']=='SKIP' for r in rows_out)})")

# ---------- CLI ----------
def main():
    ap = argparse.ArgumentParser(
        description="Validate VCF2Prot personalized proteins against bcftools/csq annotations (INFO/BCSQ)."
    )
    ap.add_argument("--vcf", required=True, help="Annotated VCF (bcftools csq). .vcf or .vcf.gz")
    ap.add_argument("--ref", required=True, help="Reference proteome FASTA used by VCF2Prot (ENST headers).")
    ap.add_argument("--personal", required=True, help="Personalized proteome FASTA from VCF2Prot (ENST or ENST_* headers).")
    ap.add_argument("--out", required=True, help="Output CSV report.")
    ap.add_argument("--transcript", default=None, help="Optional ENST to filter on (e.g., ENST00000368195).")
    ap.add_argument("--tmp", default=None, help="Optional temp folder for TSV; defaults next to --out.")

    args = ap.parse_args()

    # Produce a TSV: CHROM POS REF ALT SAMPLE INFO/BCSQ
    tsv_dir = args.tmp if args.tmp else os.path.dirname(os.path.abspath(args.out))
    os.makedirs(tsv_dir, exist_ok=True)
    tbcsq_tsv = os.path.join(tsv_dir, "bcsq_dump.tsv")

    # Use INFO/BCSQ so we don't depend on %TBCSQ support.
    print("[*] Extracting INFO/BCSQ with bcftools query ...")
    with open(tbcsq_tsv, "w") as w:
        subprocess.run([
            "bcftools", "query",
            "-f", "%CHROM\t%POS\t%REF\t%ALT\t[%SAMPLE]\t%INFO/BCSQ\n",
            args.vcf
        ], check=True, stdout=w)

    print("[*] Validating missense changes against FASTAs ...")
    validate_rows_from_tsv(
        tsv_path=tbcsq_tsv,
        ref_fasta=args.ref,
        personal_fasta=args.personal,
        out_csv=args.out,
        transcript_filter=args.transcript
    )

if __name__ == "__main__":
    main()
