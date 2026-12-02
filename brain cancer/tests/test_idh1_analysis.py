"""
Unit tests for the pure logic in idh1_glioma_mutation_analysis.py: everything
that doesn't require a live NCBI connection. Run with:

    pip install -r requirements-dev.txt
    pytest tests/
"""

import os
import sys

import pandas as pd
import pytest
from Bio.Seq import Seq

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from idh1_glioma_mutation_analysis import (
    build_missense_landscape,
    classification_and_conditions,
    extract_hotspot_variants,
    parse_args,
    parse_protein_position,
)


# parse_protein_position


@pytest.mark.parametrize("protein_change,expected", [
    ("R132H", 132),
    ("K3Q", 3),
    ("M1V", 1),
    ("R132C", 132),
])
def test_parse_protein_position_valid(protein_change, expected):
    assert parse_protein_position(protein_change) == expected


@pytest.mark.parametrize("protein_change", [
    None,
    "",
    "R132",          # missing trailing residue
    "132H",          # missing leading residue
    "R132HX",        # not a simple single-substitution notation
    "p.R132H",       # HGVS-prefixed, not the bare form this function expects
])
def test_parse_protein_position_invalid(protein_change):
    assert parse_protein_position(protein_change) is None



# classification_and_conditions


def test_classification_and_conditions_merges_blocks_and_dedupes_conditions():
    variant = {
        "germline_classification": {
            "description": "Pathogenic",
            "trait_set": [
                {"trait_name": "Astrocytoma IDH-mutant"},
                {"trait_name": "not provided"},  # should be dropped
            ],
        },
        "oncogenicity_classification": {
            "description": "Oncogenic",
            "trait_set": [{"trait_name": "Astrocytoma IDH-mutant"}],  # duplicate condition
        },
    }
    classification, conditions = classification_and_conditions(variant)
    assert classification == "Pathogenic; Oncogenic"
    assert conditions == "Astrocytoma IDH-mutant"


def test_classification_and_conditions_handles_missing_blocks():
    classification, conditions = classification_and_conditions({})
    assert classification == "Not classified"
    assert conditions == ""


# extract_hotspot_variants — the core in-silico verification logic
#
# Synthetic 3-codon reference: ATG (M) | CGT (R) | TAA
# Codon 2 (hotspot) = "CGT" = Arg (R), occupying 1-indexed nt positions 4-6.

REF_CDS = Seq("ATGCGTTAA")
REF_PROTEIN = Seq("MR*")
HOTSPOT_CODON = 2


def test_extract_hotspot_variants_confirms_correct_call():
    # c.5G>A: codon "CGT" -> "CAT" = His. Label agrees -> verified True.
    records = {
        "1": {
            "protein_change": "R2H",
            "variation_set": [{"cdna_change": "c.5G>A"}],
            "supporting_submissions": {"scv": ["SCV001"]},
        },
    }
    hotspot_df, hotspot_by_aa = extract_hotspot_variants(records, REF_CDS, REF_PROTEIN, HOTSPOT_CODON)
    assert len(hotspot_df) == 1
    row = hotspot_df.iloc[0]
    assert row["protein_change"] == "R2H"
    assert bool(row["in_silico_verified"]) is True  # pandas may box this as numpy.bool_
    assert "H" in hotspot_by_aa


def test_extract_hotspot_variants_catches_mislabeled_call():
    # Same nucleotide change (-> His) but the record claims Trp -> verified False.
    records = {
        "1": {
            "protein_change": "R2W",
            "variation_set": [{"cdna_change": "c.5G>A"}],
            "supporting_submissions": {"scv": []},
        },
    }
    hotspot_df, _ = extract_hotspot_variants(records, REF_CDS, REF_PROTEIN, HOTSPOT_CODON)
    assert bool(hotspot_df.iloc[0]["in_silico_verified"]) is False


def test_extract_hotspot_variants_leaves_out_of_range_cdna_unverified():
    # cDNA position 9 is outside codon 2's range (4-6) -> can't verify from this field.
    records = {
        "1": {
            "protein_change": "R2H",
            "variation_set": [{"cdna_change": "c.9A>T"}],
            "supporting_submissions": {"scv": []},
        },
    }
    hotspot_df, _ = extract_hotspot_variants(records, REF_CDS, REF_PROTEIN, HOTSPOT_CODON)
    assert hotspot_df.iloc[0]["in_silico_verified"] is None


def test_extract_hotspot_variants_ignores_non_hotspot_codons():
    records = {
        "1": {"protein_change": "M1V", "variation_set": [{"cdna_change": "c.1A>G"}],
              "supporting_submissions": {"scv": []}},
        "2": {"protein_change": "R2H", "variation_set": [{"cdna_change": "c.5G>A"}],
              "supporting_submissions": {"scv": []}},
    }
    hotspot_df, _ = extract_hotspot_variants(records, REF_CDS, REF_PROTEIN, HOTSPOT_CODON)
    assert len(hotspot_df) == 1
    assert hotspot_df.iloc[0]["protein_change"] == "R2H"


def test_extract_hotspot_variants_empty_input_returns_empty_frame_with_columns():
    hotspot_df, hotspot_by_aa = extract_hotspot_variants({}, REF_CDS, REF_PROTEIN, HOTSPOT_CODON)
    assert hotspot_df.empty
    assert hotspot_by_aa == {}
    assert "in_silico_verified" in hotspot_df.columns


# build_missense_landscape

def test_build_missense_landscape_flags_hotspot_codon():
    records = {
        "1": {"protein_change": "M1V", "supporting_submissions": {"scv": []}},
        "2": {"protein_change": "R2H", "supporting_submissions": {"scv": ["SCV001"]}},
    }
    landscape_df = build_missense_landscape(records, HOTSPOT_CODON)
    assert list(landscape_df["is_hotspot_codon"]) == [False, True]
    assert list(landscape_df["codon_position"]) == [1, 2]  # sorted by position


def test_build_missense_landscape_skips_unparsable_changes():
    records = {
        "1": {"protein_change": "splice_variant", "supporting_submissions": {"scv": []}},
        "2": {"protein_change": "R2H", "supporting_submissions": {"scv": []}},
    }
    landscape_df = build_missense_landscape(records, HOTSPOT_CODON)
    assert len(landscape_df) == 1


# CLI parsing

def test_parse_args_defaults_to_idh1_r132():
    args = parse_args([])
    assert args.gene == "IDH1"
    assert args.accession == "NP_005887.2"
    assert args.hotspot_codon == 132
    assert args.refresh is False


def test_parse_args_accepts_a_different_gene_and_codon():
    args = parse_args(["--gene", "TP53", "--accession", "NP_000537.3",
                        "--hotspot-codon", "175", "--refresh"])
    assert args.gene == "TP53"
    assert args.accession == "NP_000537.3"
    assert args.hotspot_codon == 175
    assert args.refresh is True
