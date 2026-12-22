"""Compound pairs in single-sample families, with and without phasing"""

from typing import Optional

from genmod.annotate_models.genetic_models import check_genetic_models
from genmod.pedigree import FamilyParser
from genmod.vcf_tools import Genotype

SINGLETON_PED = [
    "#FamilyID\tSampleID\tFather\tMother\tSex\tPhenotype\n",
    "1\tproband\t0\t0\t1\t2\n",
]

HEALTHY_SINGLETON_PED = [
    "#FamilyID\tSampleID\tFather\tMother\tSex\tPhenotype\n",
    "1\tproband\t0\t0\t1\t1\n",
]


def make_variant(gt: str, ps: Optional[str] = None) -> dict:
    """Return a variant in gene GENE1 with the given call for the proband, optionally with a PS"""
    return {
        "CHROM": "1",
        "annotation": {"GENE1"},
        "FORMAT": "GT" if ps is None else "GT:PS",
        "proband": gt if ps is None else f"{gt}:{ps}",
        "genotypes": {"proband": Genotype(GT=gt)},
    }


def run_models(variant_1: dict, variant_2: dict, phased: bool, ped: list = SINGLETON_PED) -> dict:
    """Check the genetic models of two variants in the singleton and return the batch"""
    families = FamilyParser(ped).families
    batch = {"variant_1": variant_1, "variant_2": variant_2}
    check_genetic_models(batch, families, phased=phased)
    return batch


def assert_compound_pair(batch: dict, expected: bool):
    """Assert whether the two variants are annotated as an AR compound pair"""
    for variant_id, other_id in (("variant_1", "variant_2"), ("variant_2", "variant_1")):
        variant = batch[variant_id]
        assert variant["inheritance_models"]["1"]["AR_comp"] is expected
        assert (other_id in variant["compounds"]["1"]) is expected


def test_singleton_unphased_pair_is_compound():
    # GIVEN an affected singleton heterozygous for two unphased variants in the same gene
    variant_1 = make_variant("0/1")
    variant_2 = make_variant("0/1")

    # WHEN checking the genetic models
    batch = run_models(variant_1, variant_2, phased=False)

    # THEN the variants are an AR compound pair
    assert_compound_pair(batch, expected=True)


def test_healthy_singleton_unphased_pair_is_not_compound():
    # GIVEN a healthy singleton heterozygous for two unphased variants in the same gene
    variant_1 = make_variant("0/1")
    variant_2 = make_variant("0/1")

    # WHEN checking the genetic models
    batch = run_models(variant_1, variant_2, phased=False, ped=HEALTHY_SINGLETON_PED)

    # THEN a healthy individual cannot carry a compound pair, so the variants are not one
    assert_compound_pair(batch, expected=False)


def test_singleton_phased_cis_pair_is_not_compound():
    # GIVEN an affected singleton with both variants on the same haplotype in the same phase set
    variant_1 = make_variant("0|1", ps="100")
    variant_2 = make_variant("0|1", ps="100")

    # WHEN checking the genetic models with phasing
    batch = run_models(variant_1, variant_2, phased=True)

    # THEN the variants are not an AR compound pair
    assert_compound_pair(batch, expected=False)


def test_singleton_phased_trans_pair_is_compound():
    # GIVEN an affected singleton with the variants on different haplotypes in the same phase set
    variant_1 = make_variant("0|1", ps="100")
    variant_2 = make_variant("1|0", ps="100")

    # WHEN checking the genetic models with phasing
    batch = run_models(variant_1, variant_2, phased=True)

    # THEN the variants are an AR compound pair
    assert_compound_pair(batch, expected=True)


def test_singleton_phased_different_phase_sets_is_compound():
    # GIVEN an affected singleton with the variants in different phase sets
    variant_1 = make_variant("0|1", ps="100")
    variant_2 = make_variant("0|1", ps="200")

    # WHEN checking the genetic models with phasing
    batch = run_models(variant_1, variant_2, phased=True)

    # THEN the phase between the variants is unknown, so they are an AR compound pair
    assert_compound_pair(batch, expected=True)


def test_singleton_cis_pair_without_phased_flag_is_compound():
    # GIVEN an affected singleton with both variants on the same haplotype in the same phase set
    variant_1 = make_variant("0|1", ps="100")
    variant_2 = make_variant("0|1", ps="100")

    # WHEN checking the genetic models without phasing
    batch = run_models(variant_1, variant_2, phased=False)

    # THEN the phase is ignored, so the variants are an AR compound pair
    assert_compound_pair(batch, expected=True)


def test_singleton_phased_flag_unphased_calls_missing_ps_is_compound():
    # GIVEN an affected singleton with unphased calls in the same gene with missing PS values
    variant_1 = make_variant("0/1", ps=".")
    variant_2 = make_variant("0/1", ps=".")

    # WHEN checking the genetic models with phasing
    batch = run_models(variant_1, variant_2, phased=True)

    # THEN the phase is unknown, so the variants are an AR compound pair
    assert_compound_pair(batch, expected=True)


def test_singleton_phased_flag_unphased_calls_same_ps_is_compound():
    # GIVEN an affected singleton with unphased calls in the same gene sharing a PS value
    variant_1 = make_variant("0/1", ps="100")
    variant_2 = make_variant("0/1", ps="100")

    # WHEN checking the genetic models with phasing
    batch = run_models(variant_1, variant_2, phased=True)

    # THEN the phase is unknown, so the variants are an AR compound pair
    assert_compound_pair(batch, expected=True)


def test_singleton_phased_flag_unphased_calls_no_ps_field_is_compound():
    # GIVEN an affected singleton with unphased calls in the same gene without a PS field
    variant_1 = make_variant("0/1")
    variant_2 = make_variant("0/1")

    # WHEN checking the genetic models with phasing
    batch = run_models(variant_1, variant_2, phased=True)

    # THEN the phase is unknown, so the variants are an AR compound pair
    assert_compound_pair(batch, expected=True)


def test_singleton_phased_flag_phased_calls_missing_ps_is_compound():
    # GIVEN an affected singleton with phased calls on the same haplotype with missing PS values
    variant_1 = make_variant("0|1", ps=".")
    variant_2 = make_variant("0|1", ps=".")

    # WHEN checking the genetic models with phasing
    batch = run_models(variant_1, variant_2, phased=True)

    # THEN the phase is unknown, so the variants are an AR compound pair
    assert_compound_pair(batch, expected=True)


def test_singleton_phased_flag_one_unphased_call_same_ps_is_compound():
    # GIVEN an affected singleton with one phased and one unphased call sharing a PS value
    variant_1 = make_variant("0|1", ps="100")
    variant_2 = make_variant("0/1", ps="100")

    # WHEN checking the genetic models with phasing
    batch = run_models(variant_1, variant_2, phased=True)

    # THEN the phase is unknown, so the variants are an AR compound pair
    assert_compound_pair(batch, expected=True)
