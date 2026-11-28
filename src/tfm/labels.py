"""Reading an openFDA drug label, in one place.

Two steps of stage 05 ask the same question of a label, "which substances does
this document actually cover", and they must not answer it differently. Step 3
uses it to avoid attributing a co-formulated drug's paediatric finding to the
candidate; step 4 uses it to avoid searching the registry under a label's
excipients. Both failures were real and both were found by auditing output, so
the logic lives here rather than being written twice.

Follows the precedent of ``tfm.siterule``: a rule that two steps share is
defined once, with the case that motivated it recorded beside it.
"""

from __future__ import annotations

import re

#: Substance lists are written with varying separators, and a few labels put
#: several ingredients in one string. Do NOT split on commas followed by
#: stereochemical/positional notation such as ``LINALOOL, (+/-)-``.
_SPLIT = re.compile(r"\s+AND\s+|;|/|,\s+(?=[A-Za-z]{3,})")

#: Long-acting depot esters that are chemically distinct prodrugs with separate
#: regulatory labels (e.g. haloperidol decanoate is an adult-only monthly depot
#: injection, whereas haloperidol/haloperidol lactate is established from age 3).
_DEPOT_ESTERS = {
    "DECANOATE", "PALMITATE", "ENANTHATE", "CYPIONATE",
    "UNDECANOATE", "HEXANOATE", "OCTANOATE", "VALERATE", "PIVALATE",
}


def substances(label: dict) -> list[str]:
    """Active substances this label lists, upper-cased, de-duplicated, in order."""
    openfda = label.get("openfda", {})
    names = openfda.get("substance_name") or openfda.get("generic_name") or []
    out: list[str] = []
    for name in names:
        for part in _SPLIT.split(str(name).upper()):
            part = part.strip()
            if part and part not in out:
                out.append(part)
    return out


def is_single_substance(label: dict) -> bool:
    """True when the label covers exactly one active substance."""
    return len(substances(label)) == 1


def is_wrong_depot_ester(label: dict, candidate_name: str) -> bool:
    """True if a single-substance label is for a depot ester not in candidate_name."""
    subs = substances(label)
    if len(subs) != 1:
        return False
    cand_tokens = set(re.findall(r"[A-Z0-9]+", candidate_name.upper()))
    sub_tokens = set(re.findall(r"[A-Z0-9]+", subs[0]))
    extra_esters = (sub_tokens & _DEPOT_ESTERS) - cand_tokens
    return bool(extra_esters)
