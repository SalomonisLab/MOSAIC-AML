"""Reading an ISCN karyotype for the labels of the fusion caller.

Used to label the cohorts the fusion caller is trained and tested on (BeatAML, TCGA-LAML, TARGET-AML, FIMM) and by the accuracy audit
(scripts/accuracy_audit). The app's own ELN logic does not use it: it reads typed karyotypes with its own grammar.

The label "complex_or_del7" is meant to mean what the report says it means: a complex karyotype, -7 or del(7q), as ELN 2022 uses them.
  * complex: three or more unrelated chromosome abnormalities (counted in the most advanced clone; a sideline written "idem" carries the
    abnormalities of its stemline), in the absence of a class-defining recurrent abnormality (t(15;17), t(8;21), inv(16) / t(16;16),
    t(9;11) and the other 11q23 rearrangements, t(6;9), inv(3) / t(3;3), t(9;22), t(1;22), t(8;16), t(5;11)(q35;p15)); a karyotype of
    gains only (three or more trisomies, no loss, no structural abnormality) is a hyperdiploid karyotype, not a complex one.
  * -7 or a deletion of 7q. A derivative or isochromosome of 7 is not read as a deletion.
The first version counted the sex-chromosome complement and the explicit -Y / -X that describes it as two abnormalities, so t(8;21) with
loss of the Y (a common pairing) came out "complex" with only two abnormalities: 61 of the 323 positives of the children's cohort, 4 of 34 in
TCGA-LAML and 6 of 146 in BeatAML. It also lost the abnormalities a sideline shares with its stemline, and read der(7) and i(7) as del(7).
"""
import re
from collections import Counter

MISSING = ("", "NAN", "NONE", "UNKNOWN", "NOT DONE", "FAILED", "NO METAPHASES", "INSUFFICIENT")

_MODAL = re.compile(r"^(\d{2}(?:\s*[~-]\s*\d{2})?)\s*(IDEM|SL|SDL\d*)?$")
_SEX_COMPLEMENT = re.compile(r"^[XY]{1,3}[C?]?$")
_EXPLICIT_SEX = re.compile(r"^[+-][XY]\b")
_REFERENCE = re.compile(r"^(IDEM|SL|SDL)(\d*)$")
_NOT_AN_ABNORMALITY = re.compile(r"^(INC|CP\d*|NORMAL|N|C|MAR\?)$")
_NUMERICAL = re.compile(r"^[+-](\d{1,2}|X|Y|MAR|R|DER|DM|MIN)\b")
_STRUCTURAL = re.compile(r"^[+-]?(T|INV|DEL|DER|ADD|INS|DUP|DIC|IDIC|I|TRP|QUAD|R|PSU|ROBT|HS|FR|TAS)\(")     # +i(17)(q10) is one abnormality
_GAIN = re.compile(r"^\+(\d{1,2}|X|Y)$")


def _clones(kar: str) -> list[list[str]]:
    out = []
    for clone in re.split(r"/+", kar):
        clone = re.sub(r"\[[^\]]*\]", "", clone.strip()).strip()          # the cell count: [20], [cp15]
        toks = [t.strip() for t in clone.split(",") if t.strip()]
        if toks:
            out.append(toks)
    return out


def abnormalities(kar_raw) -> Counter:
    """The abnormalities of the most advanced clone of an ISCN string, as {text: copies} (empty for a missing or normal karyotype).

    A sideline written idem / sl carries the abnormalities of the stemline; sdl / sdlN those of the previous / the Nth sideline.
    The sex-chromosome complement counts as an abnormality only when no explicit +X / -X / +Y / -Y in the same clone describes it."""
    kar = str(kar_raw or "").upper().strip()
    if kar in MISSING:
        return Counter()
    per_clone: list[Counter] = []
    for i, toks in enumerate(_clones(kar)):
        own: Counter = Counter()
        ref = None
        explicit_sex = any(_EXPLICIT_SEX.match(t) for t in toks[2:])
        for idx, tok in enumerate(toks):
            m = _MODAL.match(tok) if idx == 0 else None
            if m:                                                         # the modal number, which may carry idem ("48idem")
                if m.group(2):
                    ref = _REFERENCE.match(m.group(2)).groups()
                continue
            if idx == 1 and _SEX_COMPLEMENT.match(tok):
                if tok not in ("XX", "XY") and not explicit_sex:
                    own["SEX:" + tok] += 1
                continue
            r = _REFERENCE.match(tok)
            if r:
                ref = r.groups()
                continue
            if _NOT_AN_ABNORMALITY.match(tok) or re.match(r"^\d+$", tok):
                continue
            if tok.endswith("C") and re.search(r"INV\(9\)|QH\+|PSTK", tok):    # constitutional variants such as inv(9)(p11q13)c
                continue
            if _NUMERICAL.match(tok) or _STRUCTURAL.match(tok):
                own[tok] += 1
        base: Counter = Counter()
        if ref is not None and per_clone:
            kind, n = ref
            if kind in ("IDEM", "SL"):
                base = per_clone[0]
            elif n and 1 <= int(n) < len(per_clone):
                base = per_clone[int(n)]
            else:
                base = per_clone[i - 1] if i > 0 else Counter()
        per_clone.append(base | own)                                      # union keeps the larger count of each abnormality
    if not per_clone:
        return Counter()
    return max(per_clone, key=lambda c: sum(c.values()))


def is_deletion_of_7q(kar: str) -> bool:
    """-7, or del(7) with a breakpoint on the long arm. der(7), i(7) and add(7) are not read as deletions."""
    return bool(re.search(r"(^|[,/;\s])-7\b|DEL\(7\)\([^)]*Q|DEL\(7Q", kar))


_CLASS_DEFINING = re.compile(
    r"T\(15;17\)|T\(8;21\)|INV\(16\)|T\(16;16\)|T\(6;9\)|INV\(3\)|T\(3;3\)|T\(9;22\)|T\(1;22\)|T\(8;16\)|T\(5;11\)\(Q3\d|11Q23|MLL|KMT2A")
_T_A_11 = re.compile(r"T\((\d+|X|Y);11\)\(([^;)]*);([^)]*)\)")          # t(a;11)(x;y): y is the chromosome-11 breakpoint
_T_11_A = re.compile(r"T\(11;(\d+|X|Y)\)\(([^;)]*);([^)]*)\)")          # t(11;a)(x;y): x is the chromosome-11 breakpoint


def kmt2a_translocation(text) -> bool | None:
    """A translocation with chromosome 11 whose bands are given, read for KMT2A (11q23): True when a chromosome-11 breakpoint is in
    q22 to q23, False when every one is elsewhere (t(10;11)(p12;q14) is PICALM::MLLT10, t(5;11)(q35;p15) is NUP98::NSD1), None when the
    text has no translocation with chromosome 11."""
    kar = str(text or "").upper()
    seen = None
    for m in _T_A_11.finditer(kar):
        seen = bool(seen) or bool(re.search(r"Q2[23]", m.group(3)))
    for m in _T_11_A.finditer(kar):
        seen = bool(seen) or bool(re.search(r"Q2[23]", m.group(2)))
    return seen


def class_defining(kar_raw) -> bool:
    """A recurrent abnormality that defines its own class in ELN 2022 / WHO 2022 and can be read from a karyotype string."""
    kar = str(kar_raw or "").upper()
    return bool(_CLASS_DEFINING.search(kar)) or kmt2a_translocation(kar) is True


def parse_iscn_complex_or_del7(kar_raw) -> tuple[bool, bool, bool]:
    """(has_kar, is_del7, is_complex) for one karyotype string, before the class-defining exclusion (see class_defining).

    is_complex needs the word COMPLEX, or three or more abnormalities in the most advanced clone that are not a hyperdiploid karyotype."""
    kar = str(kar_raw or "").upper().strip()
    if kar in MISSING:
        return False, False, False
    is_del7 = is_deletion_of_7q(kar)
    if "COMPLEX" in kar:
        return True, is_del7, True
    abn = abnormalities(kar)
    n = sum(abn.values())
    gains_only = n > 0 and all(_GAIN.match(a) for a in abn)
    return True, is_del7, (n >= 3 and not gains_only)


def complex_or_del7(has_kar: bool, is_del7: bool, is_complex: bool, class_defining_abnormality: bool):
    """The label value: 1.0 / 0.0, or None when there is no karyotype. A karyotype with a class-defining recurrent abnormality is not
    complex or -7 / del(7q) in the ELN sense, however many abnormalities accompany it (t(8;21) with loss of the Y and del(9q)
    is core-binding-factor AML)."""
    if not has_kar:
        return None
    return 0.0 if class_defining_abnormality else float(int(is_del7 or is_complex))
