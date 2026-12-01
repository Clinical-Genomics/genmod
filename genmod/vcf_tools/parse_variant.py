"""Parse a variant line in different ways"""

import logging

logging = logging.getLogger(__name__)


def get_variant_dict(variant_line, header_line):
    """Parse a variant line

    Split a variant line and map the fields on the header columns

    Args:
        variant_line (str): A vcf variant line
        header_line (list): A list with the header columns
    Returns:
        variant_dict (dict): A variant dictionary
    """
    # logger.debug("Building variant dict from {0}".format(variant_line))

    return dict(zip(header_line, variant_line.rstrip().split("\t")))


def get_info_dict(info_line):
    """Parse a info field of a variant

    Make a dictionary from the info field of a vcf variant.
    Keys are the info keys and values are the raw strings from the vcf

    Args:
        info_line (str): The info field of a vcf variant
    Returns:
        info_dict (dict): A INFO dictionary
    """

    variant_info = {}
    for raw_info in info_line.split(";"):
        splitted_info = raw_info.split("=")
        if len(splitted_info) == 2:
            variant_info[splitted_info[0]] = splitted_info[1]
        else:
            variant_info[splitted_info[0]] = []

    return variant_info


def get_variant_id(variant_dict):
    """Build a variant id

    Build CHROM_POS_REF_ALT and sanitize ALT by stripping '<>[]:'.
    For structural variants (symbolic ALT values or SVTYPE/SVLEN in INFO),
    append _END{END} when END differs from POS, or _SVLEN{SVLEN} when SVLEN
    is present (falling back to _END{END} if END equals POS and SVLEN is
    missing).

    Args:
        variant_dict (dict): A variant dictionary

    Returns:
        variant_id (str)
    """
    chrom = variant_dict["CHROM"]
    pos = variant_dict["POS"]
    ref = variant_dict["REF"]
    alt_raw = variant_dict["ALT"]
    # There are several symbols in structural variant calls that make
    # things hard. We will strip those symbols
    bad_chars = "<>[]:"
    alt = "".join(c for c in alt_raw if c not in bad_chars)
    base_id = "_".join([chrom, pos, ref, alt])

    # For SVs (symbolic ALT or SVTYPE/SVLEN in INFO), append END/SVLEN to reduce id collisions
    info = variant_dict.get("info_dict", {})
    if "<" in alt_raw or ">" in alt_raw or info.get("SVTYPE") or info.get("SVLEN"):
        end = info.get("END")
        svlen = info.get("SVLEN")
        if end and end != pos:
            return "{}_END{}".format(base_id, end)
        if svlen:
            return "{}_SVLEN{}".format(base_id, svlen)
        if end:
            return "{}_END{}".format(base_id, end)

    return base_id


def get_vep_dict(vep_string, vep_header, allele=None):
    """Make the vep annotation into a dictionary

    This dictionary will have the alleles as keys and a list of
    dictionaries with vep annotations as values.

    Args:
        vep_list (string): A string with the CSQ annotation
        vep_header (list): A list with the vep header
        allele (str): The allele that is annotated

    Return:
        vep_dict (dict): A vep dict as described above

    """
    vep_dict = {}
    for vep_annotation in vep_string.split(","):
        inner_dict = dict(zip(vep_header, vep_annotation.split("|")))
        # If allele is annotated by vep we use that allele
        if "Allele" in inner_dict:
            allele = inner_dict["Allele"]

        if allele in vep_dict:
            vep_dict[allele].append(inner_dict)
        else:
            vep_dict[allele] = [inner_dict]

    return vep_dict
