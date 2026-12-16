"""Compound pairs in a single-sample family must still honour the phase (issue #244)"""

import pytest
from genmod.annotate_models.genetic_models import check_genetic_models
from genmod.pedigree import FamilyParser
from genmod.vcf_tools import Genotype

SINGLETON_PED = [
    "#FamilyID\tSampleID\tFather\tMother\tSex\tPhenotype\n",
    "1\tsample\t0\t0\t1\t2\n",
]


def make_variant(gt, phase_set=None):
    """Return a variant in GENE1 for the singleton with this call and phase set"""
    variant = {
        "CHROM": "1",
        "annotation": {"GENE1"},
        "genotypes": {"sample": Genotype(GT=gt)},
        "FORMAT": "GT:PS",
    }
    sample = gt if phase_set is None else f"{gt}:{phase_set}"
    variant["sample"] = sample
    return variant


def run_models(variant_1, variant_2, phased=False):
    """Check the genetic models of two variants in the singleton and return the batch"""
    families = FamilyParser(SINGLETON_PED).families
    batch = {"variant_1": variant_1, "variant_2": variant_2}
    check_genetic_models(batch, families, phased=phased)
    return batch


def test_unphased_singleton_pair_is_a_compound():
    # GIVEN a singleton with two heterozygous variants and no phase information
    variant_1 = make_variant("0/1")
    variant_2 = make_variant("0/1")

    # WHEN checking the genetic models
    batch = run_models(variant_1, variant_2, phased=False)

    # THEN the pair is a compound, same as before issue #244
    assert batch["variant_1"]["inheritance_models"]["1"]["AR_comp"] is True
    assert batch["variant_2"]["inheritance_models"]["1"]["AR_comp"] is True
    assert batch["variant_1"]["compounds"]["1"] == {"variant_2"}
    assert batch["variant_2"]["compounds"]["1"] == {"variant_1"}


@pytest.mark.parametrize("phased", [False, True])
def test_phased_trans_singleton_pair_is_a_compound(phased):
    # GIVEN a singleton whose two variants are on different haplotypes of one phase set
    variant_1 = make_variant("0|1", "12345")
    variant_2 = make_variant("1|0", "12345")

    # WHEN checking the genetic models
    batch = run_models(variant_1, variant_2, phased=phased)

    # THEN they are on different alleles and form a compound pair
    assert batch["variant_1"]["inheritance_models"]["1"]["AR_comp"] is True
    assert batch["variant_2"]["inheritance_models"]["1"]["AR_comp"] is True
    assert batch["variant_1"]["compounds"]["1"] == {"variant_2"}
    assert batch["variant_2"]["compounds"]["1"] == {"variant_1"}


def test_phased_cis_singleton_pair_is_not_a_compound():
    # GIVEN a singleton whose two variants sit on the same haplotype of one phase set
    variant_1 = make_variant("0|1", "12345")
    variant_2 = make_variant("0|1", "12345")

    # WHEN checking the genetic models
    batch = run_models(variant_1, variant_2, phased=True)

    # THEN the pair is not a compound, since both variants are on the same allele
    assert batch["variant_1"]["inheritance_models"]["1"]["AR_comp"] is False
    assert batch["variant_2"]["inheritance_models"]["1"]["AR_comp"] is False
    assert batch["variant_1"]["compounds"]["1"] == set()
    assert batch["variant_2"]["compounds"]["1"] == set()
