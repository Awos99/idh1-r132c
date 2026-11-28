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
#: several ingredients in one string.
_SPLIT = re.compile(r"\s+AND\s+|,|;|/")


def substances(label: dict) -> list[str]:
    """Active substances this label lists, upper-cased, de-duplicated, in order.

    More than one means a co-formulated product. Two consequences, both measured
    on 28 November 2026:

    - **Its paediatric section may be about the other ingredient.** Caduet is
      amlodipine with atorvastatin, and its section 8.4 establishes use "in
      pediatric patients 10 years of age and older" for *atorvastatin*. Read as
      a statement about amlodipine it is false; amlodipine's own labels say 6 to
      17.
    - **Its substance list is not a list of names for the candidate.** Benzyl
      benzoate's label is a topical product whose substances include water,
      glycerin, alcohol and FD&C Yellow No. 5. Searching a trial registry under
      those returned 502 studies, of which the first was a positron emission
      study of oxygen-15 water.
    """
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
