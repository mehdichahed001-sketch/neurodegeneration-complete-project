"""Pinned ALT orientation and explicit variant-quality/duplicate accounting."""
import math

BASES = set("ACGT")
COMPLEMENT = str.maketrans("ACGT", "TGCA")
PALINDROMIC = {frozenset("AT"), frozenset("CG")}


def finite(value):
    try:
        result = float(value)
    except (ValueError, TypeError):
        return None
    return result if math.isfinite(result) else None


def normalize(effect, other, beta, se, alt_freq, ref, opposite_strand=False, info=None):
    """Return (REF, ALT, ALT-beta, SE, ALT-frequency) or an explicit rejection code."""
    effect, other = effect.upper(), other.upper()
    if effect not in BASES or other not in BASES or effect == other:
        return None, "not_biallelic_snp"
    if frozenset((effect, other)) in PALINDROMIC:
        return None, "palindromic"
    if opposite_strand:
        effect, other = effect.translate(COMPLEMENT), other.translate(COMPLEMENT)
    if beta is None or se is None or not math.isfinite(beta) or not math.isfinite(se) or se <= 0:
        return None, "invalid_effect"
    if alt_freq is not None and not .01 <= alt_freq <= .99:
        return None, "maf"
    if info is not None and not .8 <= info <= 1:
        return None, "info"
    if ref == other:
        return (ref, effect, beta, se, alt_freq), "direct"
    if ref == effect:
        return (ref, other, -beta, se, None if alt_freq is None else 1-alt_freq), "swap"
    return None, "ref_mismatch"


def register(valid_keys, discarded, key, evidence, counts):
    """Collapse exact rsID aliases and remove all sides of a conflicting duplicate."""
    if key in discarded:
        counts["conflict_rows"] += 1
    elif key in valid_keys:
        if valid_keys[key] == evidence:
            counts["concordant_alias"] += 1
        else:
            del valid_keys[key]
            discarded.add(key)
            counts["conflict_rows"] += 2
    else:
        valid_keys[key] = evidence


def ld_alt_signs(keys, ld_rows):
    """Align signed LD order and orientation, requiring exactly one row per requested key."""
    mapped = {}
    for pos, (key, coded) in enumerate(ld_rows):
        if key in mapped or coded not in key[-2:]:
            raise ValueError("Ambiguous LD variant or allele")
        mapped[key] = (pos, 1 if coded == key[-1] else -1)
    if len(set(keys)) != len(keys):
        raise ValueError("Duplicate requested LD key")
    return [mapped[key] for key in keys]


def join_for_ld(one, two, ld_keys, lead_one, lead_two):
    shared = sorted(set(one) & set(two) & set(ld_keys))
    # Frequencies are already ALT oriented in each input.
    shared = [key for key in shared if one[key] is None or two[key] is None or abs(one[key]-two[key]) <= .15]
    denominator = min(len(one), len(two))
    return shared, (bool(denominator) and len(shared) >= 100 and len(shared)/denominator >= .8
                    and lead_one in shared and lead_two in shared)
