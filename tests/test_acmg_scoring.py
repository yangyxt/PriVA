from pathlib import Path
import sys

import pandas as pd
import pytest


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from acmg_scoring import sort_and_rank_variants  # noqa: E402


@pytest.mark.parametrize(
    ("sex", "mechanism_profile", "expected_compatibility"),
    [
        ("1", "x_linked_recessive_LOF", 1.0),
        ("2", "x_linked_recessive_LOF", 0.9),
        ("1", "x_linked_dominant_LOF", 1.0),
        ("2", "x_linked_dominant_LOF", 1.0),
        ("3", "x_linked_recessive_LOF", 0.9),
        ("3", "x_linked_dominant_LOF", 0.9),
        ("1", "x_linked_unspecified_LOF", 0.9),
    ],
)
def test_x_linked_ranking_requires_an_explicit_compatible_proband_sex(
    sex: str,
    mechanism_profile: str,
    expected_compatibility: float,
) -> None:
    variants = pd.DataFrame(
        {
            "ACMG_quant_score": [0.95],
            "BIOTYPE": ["protein_coding"],
            "PROBAND": ["0/1:20"],
            "var_plausible_patho_mechs": [mechanism_profile],
            "variant_effect": ["predicted_LOF_high_confidence"],
            "variant_lof_score": [2],
            "chrom": ["chrX"],
            "pos": [100],
            "ref": ["A"],
            "alt": ["G"],
            "variant_id": ["X:100:A-G"],
            "SYMBOL": ["TESTX"],
        }
    )
    pedigree = pd.DataFrame(
        {
            "#FamilyID": ["F1"],
            "IndividualID": ["PROBAND"],
            "Phenotype": ["2"],
            "Sex": [sex],
        }
    )

    ranked = sort_and_rank_variants(
        variants,
        pedigree,
        "F1",
        dispensable_gene_list=None,
    )

    assert ranked.iloc[0][
        "zygosity_inheritance_mechanism_compatibility"
    ] == expected_compatibility


@pytest.mark.parametrize(
    ("chrom", "mechanism_profile", "proband", "sibling", "sibling_sex", "expected"),
    [
        # Only the affected sibling carries one copy: penalised.
        ("chr1", "recessive_LOF", "0/0:20", "0/1:20", "2", 0.9),
        # A patient with two copies: no penalty.
        ("chr1", "recessive_LOF", "0/1:20", "1/1:20", "2", 1.0),
        # One copy each: penalised.
        ("chr1", "recessive_LOF", "0/1:20", "0/1:20", "2", 0.9),
        # chrX: a male sibling with one copy has a full dose.
        ("chrX", "x_linked_recessive_LOF", "0/0:20", "1:20", "1", 1.0),
        # chrX: only a female sibling carries one copy under X-linked recessive history.
        ("chrX", "x_linked_recessive_LOF", "0/0:20", "0/1:20", "2", 0.9),
    ],
)
def test_ranking_penalty_reads_every_affected_patient(
    chrom: str,
    mechanism_profile: str,
    proband: str,
    sibling: str,
    sibling_sex: str,
    expected: float,
) -> None:
    variants = pd.DataFrame(
        {
            "ACMG_quant_score": [0.95],
            "BIOTYPE": ["protein_coding"],
            "PROBAND": [proband],
            "SIB": [sibling],
            "var_plausible_patho_mechs": [mechanism_profile],
            "variant_effect": ["predicted_LOF_high_confidence"],
            "variant_lof_score": [2],
            "chrom": [chrom],
            "pos": [100],
            "ref": ["A"],
            "alt": ["G"],
            "variant_id": ["1:100:A-G"],
            "SYMBOL": ["TESTGENE"],
        }
    )
    pedigree = pd.DataFrame(
        {
            "#FamilyID": ["F1", "F1"],
            "IndividualID": ["PROBAND", "SIB"],
            "Phenotype": ["2", "2"],
            "Sex": ["2", sibling_sex],
        }
    )

    ranked = sort_and_rank_variants(
        variants,
        pedigree,
        "F1",
        dispensable_gene_list=None,
    )

    assert ranked.iloc[0][
        "zygosity_inheritance_mechanism_compatibility"
    ] == expected


def test_ranking_penalty_stays_off_without_a_pedigree() -> None:
    variants = pd.DataFrame(
        {
            "ACMG_quant_score": [0.95],
            "BIOTYPE": ["protein_coding"],
            "PROBAND": ["0/1:20"],
            "var_plausible_patho_mechs": ["recessive_LOF"],
            "variant_effect": ["predicted_LOF_high_confidence"],
            "variant_lof_score": [2],
            "chrom": ["chr1"],
            "pos": [100],
            "ref": ["A"],
            "alt": ["G"],
            "variant_id": ["1:100:A-G"],
            "SYMBOL": ["TESTGENE"],
        }
    )

    ranked = sort_and_rank_variants(variants, None, None, dispensable_gene_list=None)

    assert ranked.iloc[0]["zygosity_inheritance_mechanism_compatibility"] == 1.0
