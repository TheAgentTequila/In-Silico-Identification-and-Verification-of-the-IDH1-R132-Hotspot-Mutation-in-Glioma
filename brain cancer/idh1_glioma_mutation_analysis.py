"""
Codon-hotspot mutation analysis for a human gene, using Biopython + NCBI Entrez.

Defaults to IDH1 R132 in glioma, the single most diagnostic molecular mutation in
diffuse glioma, but every gene/accession/codon-specific value is a CLI argument so
the same pipeline can be pointed at a different reference protein and hotspot codon
without editing the code.

For a given gene and codon:
  1. Fetches the reference protein + CDS from NCBI RefSeq and confirms the CDS
     translates to exactly the fetched protein.
  2. Fetches a clinically-curated missense variant catalog from NCBI ClinVar.
  3. Filters for substitutions at the hotspot codon, and independently verifies
     each one in silico: applies the reported cDNA change to the reference CDS
     and translates the resulting codon, rather than trusting ClinVar's
     `protein_change` label at face value.
  4. Builds the full missense-variant-by-codon-position landscape (for context:
     is the hotspot actually an outlier, or one of many similarly-reported sites?).
  5. Screens any real nucleotide sequences deposited directly in GenBank for the
     same gene/codon, via local pairwise alignment (both orientations).
  6. Writes CSV reports and summary plots to the output directory.

Usage:
    python idh1_glioma_mutation_analysis.py
    python idh1_glioma_mutation_analysis.py --gene IDH1 --accession NP_005887.2 --hotspot-codon 132
    python idh1_glioma_mutation_analysis.py --refresh   # ignore cache, re-fetch live from NCBI

Run `python idh1_glioma_mutation_analysis.py --help` for the full list of options.
"""

import argparse
import json
import os
import re

import pandas as pd
import matplotlib.pyplot as plt
from Bio import Entrez, SeqIO, Align
from Bio.Seq import Seq

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")
OUTPUT_DIR = os.path.join(BASE_DIR, "output")

DEFAULT_GENE = "IDH1"
DEFAULT_ACCESSION = "NP_005887.2"  # IDH1, isocitrate dehydrogenase [NADP] cytoplasmic
DEFAULT_HOTSPOT_CODON = 132
DEFAULT_CLINVAR_RETMAX = 500
# NCBI's usage policy requires an identifying email on Entrez requests. Override
# with --email if you are not Abhirama S Kashyap.
DEFAULT_EMAIL = "kashyapabhirama@gmail.com"


def parse_args(argv=None):
    """Build the CLI. Every gene/codon-specific value defaults to the IDH1/glioma
    case but can be overridden to point the same pipeline at a different gene."""
    parser = argparse.ArgumentParser(
        description=(
            "Identify and in-silico verify a codon hotspot for a gene using NCBI "
            "ClinVar (curated variant catalog) and real GenBank nucleotide "
            "specimens, via Biopython/Entrez. Defaults to IDH1 R132 in glioma."
        ),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--gene", default=DEFAULT_GENE,
                         help="Gene symbol; used to build default ClinVar/GenBank "
                              "queries and cache/output filenames")
    parser.add_argument("--accession", default=DEFAULT_ACCESSION,
                         help="RefSeq protein accession for the reference sequence")
    parser.add_argument("--hotspot-codon", type=int, default=DEFAULT_HOTSPOT_CODON,
                         help="1-indexed codon position to treat as the hotspot")
    parser.add_argument("--clinvar-query", default=None,
                         help='Override the default ClinVar esearch query '
                              '(default: \'<gene>[gene] AND "missense variant"'
                              '[molecular consequence]\')')
    parser.add_argument("--genbank-query", default=None,
                         help="Override the default GenBank/nuccore esearch query")
    parser.add_argument("--retmax", type=int, default=DEFAULT_CLINVAR_RETMAX,
                         help="Max ClinVar records to retrieve")
    parser.add_argument("--email", default=DEFAULT_EMAIL,
                         help="Email address to identify yourself to NCBI Entrez "
                              "(required by NCBI's usage policy)")
    parser.add_argument("--data-dir", default=None,
                         help="Directory for fetched/cached data (default: "
                              "<script_dir>/data)")
    parser.add_argument("--output-dir", default=None,
                         help="Directory for CSV/plot outputs (default: "
                              "<script_dir>/output)")
    parser.add_argument("--refresh", action="store_true",
                         help="Ignore any cached files and re-fetch live from NCBI")
    return parser.parse_args(argv)


def fetch_reference(accession, gene, data_dir, refresh=False):
    """Fetch reference protein + CDS for `accession` from NCBI
    RefSeq, and confirm the CDS translates to exactly the fetched protein —
    a sanity check against accession/table mismatches before anything downstream
    trusts this sequence."""
    cds_path = os.path.join(data_dir, f"reference_{gene}_cds.fasta")
    prot_path = os.path.join(data_dir, f"reference_{gene}_protein.fasta")

    if refresh or not os.path.exists(cds_path):
        handle = Entrez.efetch(db="protein", id=accession, rettype="fasta_cds_na",
                                retmode="text")
        with open(cds_path, "w") as f:
            f.write(handle.read())
        handle.close()

    if refresh or not os.path.exists(prot_path):
        handle = Entrez.efetch(db="protein", id=accession, rettype="fasta",
                                retmode="text")
        with open(prot_path, "w") as f:
            f.write(handle.read())
        handle.close()

    ref_cds_record = SeqIO.read(cds_path, "fasta")
    ref_protein_record = SeqIO.read(prot_path, "fasta")

    translated = str(ref_cds_record.seq.translate(table=1, cds=True))
    if translated != str(ref_protein_record.seq):
        raise ValueError(
            f"Reference CDS translation does not match reference protein "
            f"sequence for {accession}"
        )

    return ref_cds_record, ref_protein_record


def fetch_clinvar_missense_variants(query, retmax, gene, data_dir, refresh=False):
    """Retrieve ClinVar missense-variant DocSums matching `query`.

    Uses esummary with retmode="json", parsed with the stdlib json module rather
    than Biopython's Entrez.read() XML parser, because ClinVar's DocSum schema
    doesn't map cleanly onto Biopython's built-in XML summary parser."""
    cache_path = os.path.join(data_dir, f"{gene.lower()}_clinvar_missense_variants.json")
    if not refresh and os.path.exists(cache_path):
        with open(cache_path, "r", encoding="utf-8") as f:
            return json.load(f)

    search_handle = Entrez.esearch(db="clinvar", term=query, retmax=retmax)
    search_result = Entrez.read(search_handle)
    search_handle.close()
    ids = search_result["IdList"]

    records = {}
    for i in range(0, len(ids), 100):
        chunk = ids[i:i + 100]
        summary_handle = Entrez.esummary(db="clinvar", id=",".join(chunk), retmode="json")
        summary_json = json.loads(summary_handle.read())
        summary_handle.close()
        result = summary_json["result"]
        for uid in result["uids"]:
            records[uid] = result[uid]

    with open(cache_path, "w", encoding="utf-8") as f:
        json.dump(records, f)

    return records


def classification_and_conditions(variant):
    """Collapse a ClinVar DocSum's germline/oncogenicity/clinical-impact
    classification blocks into a single display string, and collect the
    distinct linked condition names (dropping the placeholder "not provided")."""
    classifications = []
    conditions = set()
    for key in ("germline_classification", "oncogenicity_classification",
                "clinical_impact_classification"):
        block = variant.get(key)
        if not block:
            continue
        description = block.get("description")
        if description:
            classifications.append(description)
        for trait in block.get("trait_set") or []:
            name = trait.get("trait_name")
            if name and name != "not provided":
                conditions.add(name)
    classification = "; ".join(dict.fromkeys(classifications)) if classifications else "Not classified"
    return classification, "; ".join(sorted(conditions))


def parse_protein_position(protein_change):
    """Extract the integer codon position from a simple `<ref><pos><alt>` protein
    change string (e.g. "R132H" -> 132). Returns None for missing or non-simple
    (e.g. frameshift/indel) notation."""
    if not protein_change:
        return None
    match = re.match(r"^[A-Za-z](\d+)[A-Za-z]$", protein_change)
    if not match:
        return None
    return int(match.group(1))


def extract_hotspot_variants(records, ref_cds_seq, ref_protein_seq, hotspot_codon):
    """Filter ClinVar records to missense substitutions at `hotspot_codon`
    (determined from the actual reference protein, not assumed), and
    independently verify each one: parse its HGVS cDNA change, apply it to the
    reference CDS, translate the resulting codon, and compare against the
    amino-acid change ClinVar reports — rather than trusting the label."""
    ref_aa = str(ref_protein_seq[hotspot_codon - 1])
    hotspot_pattern = re.compile(rf"^{re.escape(ref_aa)}{hotspot_codon}[A-Z]$")

    codon_start_nt = (hotspot_codon - 1) * 3 + 1  # 1-indexed first nt of the codon
    codon_end_nt = codon_start_nt + 2
    codon_start_idx = codon_start_nt - 1  # 0-indexed slice start into ref_cds_seq

    rows = []
    hotspot_by_mutant_aa = {}

    for uid, variant in records.items():
        protein_change = variant.get("protein_change", "")
        if not hotspot_pattern.match(protein_change or ""):
            continue

        mutant_aa = protein_change[-1]
        variation_set = variant.get("variation_set") or [{}]
        cdna_change = variation_set[0].get("cdna_change", "")

        verified = None
        cdna_match = re.match(r"^c\.(\d+)([ACGT])>([ACGT])$", cdna_change or "")
        if cdna_match:
            pos, ref_base, alt_base = int(cdna_match.group(1)), cdna_match.group(2), cdna_match.group(3)
            if codon_start_nt <= pos <= codon_end_nt:
                if str(ref_cds_seq[pos - 1]).upper() == ref_base:
                    mutant_cds = str(ref_cds_seq[:pos - 1]) + alt_base + str(ref_cds_seq[pos:])
                    translated_aa = str(Seq(mutant_cds[codon_start_idx:codon_start_idx + 3]).translate())
                    verified = translated_aa == mutant_aa
                else:
                    verified = False
            # else: reported cDNA position falls outside this codon — leave
            # `verified` as None rather than silently mis-scoring it.

        classification, conditions = classification_and_conditions(variant)
        submission_count = len((variant.get("supporting_submissions") or {}).get("scv", []))

        row = {
            "accession": variant.get("accession", uid),
            "protein_change": protein_change,
            "cdna_change": cdna_change,
            "classification": classification,
            "conditions": conditions,
            "submission_count": submission_count,
            "in_silico_verified": verified,
        }
        rows.append(row)
        hotspot_by_mutant_aa[mutant_aa] = row

    columns = ["accession", "protein_change", "cdna_change", "classification",
               "conditions", "submission_count", "in_silico_verified"]
    if rows:
        hotspot_df = pd.DataFrame(rows, columns=columns).sort_values(
            "submission_count", ascending=False)
    else:
        hotspot_df = pd.DataFrame(columns=columns)
    return hotspot_df, hotspot_by_mutant_aa


def build_missense_landscape(records, hotspot_codon):
    """Build a table of every parsable missense variant (any codon position),
    for the position-vs-submission-count scatter — the context that shows
    whether the hotspot codon is actually a statistical outlier."""
    rows = []
    for uid, variant in records.items():
        protein_change = variant.get("protein_change", "")
        position = parse_protein_position(protein_change)
        if position is None:
            continue
        classification, conditions = classification_and_conditions(variant)
        submission_count = len((variant.get("supporting_submissions") or {}).get("scv", []))
        rows.append({
            "accession": variant.get("accession", uid),
            "protein_change": protein_change,
            "codon_position": position,
            "classification": classification,
            "conditions": conditions,
            "submission_count": submission_count,
            "is_hotspot_codon": position == hotspot_codon,
        })
    columns = ["accession", "protein_change", "codon_position", "classification",
               "conditions", "submission_count", "is_hotspot_codon"]
    if rows:
        return pd.DataFrame(rows, columns=columns).sort_values("codon_position")
    return pd.DataFrame(columns=columns)


def make_aligner():
    """Local pairwise aligner, parameters shared with the companion rpoB
    (M. tuberculosis rifampicin-resistance) project for methodological
    consistency across both hotspot-verification pipelines."""
    aligner = Align.PairwiseAligner()
    aligner.mode = "local"
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5
    return aligner


def best_alignment(aligner, ref_seq, query_seq):
    """Align `query_seq` to `ref_seq` in both orientations and return whichever
    scores higher, since GenBank submissions aren't guaranteed to be deposited
    in coding-strand orientation."""
    forward = aligner.align(ref_seq, query_seq)[0]
    rc_seq = query_seq.reverse_complement()
    reverse = aligner.align(ref_seq, rc_seq)[0]
    if reverse.score > forward.score:
        return reverse, rc_seq, True
    return forward, query_seq, False


def fetch_genbank_specimens(query, gene, data_dir, refresh=False):
    """Retrieve (or load cached) real GenBank nucleotide records matching `query`
    — i.e. actual deposited sequences, as opposed to ClinVar's curated variant
    catalog."""
    fasta_path = os.path.join(data_dir, f"genbank_{gene.lower()}_specimens.fasta")
    if not refresh and os.path.exists(fasta_path):
        return list(SeqIO.parse(fasta_path, "fasta"))

    search_handle = Entrez.esearch(db="nuccore", term=query, retmax=50)
    search_result = Entrez.read(search_handle)
    search_handle.close()
    ids = search_result["IdList"]

    fetch_handle = Entrez.efetch(db="nuccore", id=ids, rettype="fasta", retmode="text")
    data = fetch_handle.read()
    fetch_handle.close()
    with open(fasta_path, "w") as f:
        f.write(data)

    return list(SeqIO.parse(fasta_path, "fasta"))


def screen_genbank_specimens(records, ref_cds_seq, aligner, hotspot_by_mutant_aa, hotspot_codon):
    """Align each real GenBank specimen to the reference CDS, read off whatever
    it has at the hotspot codon, and flag specimens not fully covering the codon
    rather than silently mis-scoring them as wild type."""
    codon_start = (hotspot_codon - 1) * 3
    codon_end = codon_start + 3
    ref_aa = str(Seq(str(ref_cds_seq[codon_start:codon_end])).translate())

    rows = []
    for record in records:
        alignment, used_seq, was_revcomp = best_alignment(aligner, ref_cds_seq, record.seq)
        target_blocks, query_blocks = alignment.aligned

        codon_bases = {}
        for (t_start, t_end), (q_start, q_end) in zip(target_blocks, query_blocks):
            ref_block = str(ref_cds_seq[t_start:t_end])
            query_block = str(used_seq[q_start:q_end])
            for i, (r_base, q_base) in enumerate(zip(ref_block, query_block)):
                ref_pos = t_start + i
                if codon_start <= ref_pos < codon_end:
                    codon_bases[ref_pos] = q_base

        covers_codon = len(codon_bases) == 3
        isolate_aa = None
        mutation = None
        known_hotspot = False
        if covers_codon:
            isolate_nt = "".join(codon_bases[p] for p in range(codon_start, codon_end))
            isolate_aa = str(Seq(isolate_nt).translate())
            if isolate_aa != ref_aa:
                mutation = f"{ref_aa}{hotspot_codon}{isolate_aa}"
                known_hotspot = isolate_aa in hotspot_by_mutant_aa

        rows.append({
            "accession": record.id,
            "description": record.description,
            "reverse_complement": was_revcomp,
            "alignment_score": alignment.score,
            f"covers_codon_{hotspot_codon}": covers_codon,
            f"codon_{hotspot_codon}_ref_aa": ref_aa,
            f"codon_{hotspot_codon}_isolate_aa": isolate_aa,
            "mutation": mutation,
            "known_hotspot_mutation": known_hotspot,
        })

    return pd.DataFrame(rows)


def plot_results(hotspot_df, landscape_df, gene, hotspot_codon, output_dir):
    """Write the two summary plots: the full missense landscape (position vs.
    submission count, hotspot circled) and a bar chart of the hotspot's own
    substitutions."""
    fig, ax = plt.subplots(figsize=(11, 5))
    colors = []
    for classification in landscape_df["classification"]:
        c_lower = classification.lower()
        if "pathogenic" in c_lower or "oncogenic" in c_lower:
            colors.append("#c0392b")
        elif "benign" in c_lower:
            colors.append("#2980b9")
        else:
            colors.append("#95a5a6")

    ax.scatter(landscape_df["codon_position"], landscape_df["submission_count"],
               c=colors, alpha=0.7, edgecolors="none")
    hotspot_rows = landscape_df[landscape_df["is_hotspot_codon"]]
    ax.scatter(hotspot_rows["codon_position"], hotspot_rows["submission_count"],
               facecolors="none", edgecolors="black", s=120, linewidths=1.5,
               label=f"Codon {hotspot_codon} (hotspot)")
    ax.set_xlabel(f"{gene} codon position")
    ax.set_ylabel("ClinVar submission count")
    ax.set_title(f"{gene} ClinVar missense variant landscape")
    ax.legend(loc="upper right")
    fig.tight_layout()
    fig.savefig(os.path.join(output_dir, f"{gene.lower()}_missense_position_plot.png"), dpi=150)
    plt.close(fig)

    if not hotspot_df.empty:
        fig, ax = plt.subplots(figsize=(8, 4.5))
        ordered = hotspot_df.sort_values("submission_count", ascending=False)
        ax.bar(ordered["protein_change"], ordered["submission_count"], color="#8e44ad")
        ax.set_xlabel(f"Codon {hotspot_codon} substitution")
        ax.set_ylabel("ClinVar submission count")
        ax.set_title(f"{gene} codon {hotspot_codon} hotspot substitutions (ClinVar)")
        fig.tight_layout()
        fig.savefig(os.path.join(output_dir, f"{gene.lower()}_hotspot_frequency.png"), dpi=150)
        plt.close(fig)


def main(argv=None):
    args = parse_args(argv)
    Entrez.email = args.email

    data_dir = args.data_dir or DATA_DIR
    output_dir = args.output_dir or OUTPUT_DIR
    os.makedirs(data_dir, exist_ok=True)
    os.makedirs(output_dir, exist_ok=True)

    gene = args.gene
    hotspot_codon = args.hotspot_codon
    clinvar_query = args.clinvar_query or (
        f'{gene}[gene] AND "missense variant"[molecular consequence]'
    )
    genbank_query = args.genbank_query or (
        f'{gene}[Gene] AND "Homo sapiens"[Organism] '
        f'AND ("partial cds"[Title] OR "exon 4"[Title])'
    )

    print(f"Fetching reference {gene} ({args.accession})...")
    ref_cds_record, ref_protein_record = fetch_reference(
        args.accession, gene, data_dir, args.refresh)
    ref_aa_at_hotspot = str(ref_protein_record.seq[hotspot_codon - 1])
    print(f"Reference CDS length: {len(ref_cds_record.seq)} nt, "
          f"protein length: {len(ref_protein_record.seq)} aa, "
          f"codon {hotspot_codon} = {ref_aa_at_hotspot}")

    print(f"Fetching {gene} missense variant catalog from ClinVar...")
    clinvar_records = fetch_clinvar_missense_variants(
        clinvar_query, args.retmax, gene, data_dir, args.refresh)
    print(f"Retrieved {len(clinvar_records)} ClinVar missense variant records")

    hotspot_df, hotspot_by_mutant_aa = extract_hotspot_variants(
        clinvar_records, ref_cds_record.seq, ref_protein_record.seq, hotspot_codon)
    hotspot_df.to_csv(
        os.path.join(output_dir, f"{gene.lower()}_clinvar_hotspot_variants.csv"),
        index=False)
    if len(hotspot_df):
        print(f"Found {len(hotspot_df)} codon-{hotspot_codon} hotspot variants: "
              f"{', '.join(hotspot_df['protein_change'])}")
    else:
        print(f"No codon-{hotspot_codon} missense variants found in the fetched "
              f"ClinVar records.")

    landscape_df = build_missense_landscape(clinvar_records, hotspot_codon)
    landscape_df.to_csv(
        os.path.join(output_dir, f"{gene.lower()}_clinvar_missense_landscape.csv"),
        index=False)

    print(f"Fetching real GenBank {gene} specimen sequences...")
    specimen_records = fetch_genbank_specimens(genbank_query, gene, data_dir, args.refresh)
    print(f"Retrieved {len(specimen_records)} GenBank specimen sequences")

    aligner = make_aligner()
    specimen_df = screen_genbank_specimens(
        specimen_records, ref_cds_record.seq, aligner, hotspot_by_mutant_aa, hotspot_codon)
    specimen_df.to_csv(
        os.path.join(output_dir, f"genbank_{gene.lower()}_specimen_screen.csv"),
        index=False)
    n_mutant = specimen_df["mutation"].notna().sum()
    print(f"{n_mutant}/{len(specimen_df)} GenBank specimens carry a "
          f"codon-{hotspot_codon} mutation")

    print("Generating plots...")
    plot_results(hotspot_df, landscape_df, gene, hotspot_codon, output_dir)

    print("Done. See the 'data' and 'output' directories.")


if __name__ == "__main__":
    main()
