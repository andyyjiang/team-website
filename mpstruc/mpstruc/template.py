"""Read the curators' working checklist (a Word file) into structured rows.

    python -m mpstruc.template parse [--docx PATH]   # parse, cache rows + split, print counts
    python -m mpstruc.template check [N]             # print N random parsed rows for a hand check (local only)

The checklist is private curation data. It lives only in the gitignored
``cache/template/`` folder, and so does everything parsed from it
(``cache/template/rows.json``, ``cache/template/split.json``). Nothing in this
module embeds its content; reports built from it carry aggregate numbers only.

The file holds one table of four columns:

    [0] row number, curator, date, check marks, sometimes 'Ok for upload'
    [1] main PDB ID
    [2] the entry as curators write it for mpstruc:
            Name: Species  E  (expressed in Host), 3.10 Å
            cryo-EM structure
            <what differs>, 3.52 Å: 9ABC          (one line per related structure)
        sometimes preceded by the family master's own line ('9XYZ: ...')
    [3] Family / Subfamily / 'Not unique, family master: 9XYZ' or 'Unique family master' /
        'PubMed ID: ...' / 'Sort after 9XYZ' / comments / 'Ready for upload'

Formatting carries the review (the user's words: "anything that has ready to
upload is reviewed by my supervisor; anything that is red is correct, grayed
out is incorrect"). Each run is read from the document XML directly:

    red   (FF0000, 990000, C82613: r >= 0x90, r - max(g, b) >= 0x80)  the supervisor's correction
    gray  (CCCCCC, 999999: neutral, 0x90 <= level < 0xFF)             struck-out, incorrect text
    w:strike                                                          removed too
    anything else (000000, 222222, 333333, 505050, 'auto', blank)     normal text

Colours set by a paragraph or character style (styles.xml) count; an explicit
'auto' on a run resets them to normal (Word renders it black).

Every paragraph is kept in three versions: `final` (all but gray/struck runs:
the supervisor-approved text), `original` (all but red runs: what was written
before the correction) and the list of `edits` (gray -> red pairs with context).
Sub/superscript runs are written as mpstruc markup (<sub>, <sup>). Dropping a
gray run keeps one space where it held the only separator between two words.

Decisions written outside the labelled fields are applied too: a red sentence
such as 'let's make 9ABC a unique protein' or 'Not unique, family master: 9XYZ'
overrides the labelled master, and so does a Word comment (word/comments.xml)
that decides 'list 9ABC ... as unique proteins'; each row keeps its comments
(`wordComments`) and the overridden label (`masterLabelled`) for review. In the
entry column, '//...//' asides and the copies of already listed entries after
'In mpstruc-' are notes, not related lines, and the main PDB is never its own
related line. Highlighting (w:highlight, w:shd) carries no review meaning and
is not read.
"""
from __future__ import annotations

import argparse
import hashlib
import html
import json
import random
import re
import sys
import zipfile
from collections import Counter
from pathlib import Path
from xml.etree import ElementTree as ET

from .report import ROOT

TEMPLATE_DIR = ROOT / "cache" / "template"
ROWS_JSON = TEMPLATE_DIR / "rows.json"
SPLIT_JSON = TEMPLATE_DIR / "split.json"
PARSER_VERSION = 5
HELDOUT_SHARE = 0.30

W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
DOMAIN_LETTERS = {"E": "Eukaryota", "B": "Bacteria", "A": "Archaea", "V": "Viruses"}

# ---------------------------------------------------------------- locating the file


def find_docx(path: str | Path | None = None) -> Path:
    """The checklist: `path`, else the newest .docx in cache/template/."""
    if path:
        return Path(path)
    found = sorted(TEMPLATE_DIR.glob("*.docx"), key=lambda p: p.stat().st_mtime, reverse=True)
    if not found:
        raise FileNotFoundError(f"no checklist (.docx) in {TEMPLATE_DIR}; put the curators' file there "
                                "(it is gitignored and must never be committed)")
    return found[0]


def download(url: str, dest: Path | None = None) -> Path:
    """Fetch a shared Google Docs/Drive Word file as .docx into cache/template/ (gitignored)."""
    import urllib.request
    m = re.search(r"/d/([A-Za-z0-9_-]{20,})", url)
    if not m:
        raise ValueError("not a Google Docs/Drive link")
    export = f"https://docs.google.com/document/d/{m.group(1)}/export?format=docx"
    dest = dest or TEMPLATE_DIR / "checklist.docx"
    dest.parent.mkdir(parents=True, exist_ok=True)
    req = urllib.request.Request(export, headers={"User-Agent": "mpstruc-curation-tool"})
    with urllib.request.urlopen(req, timeout=120) as r:
        dest.write_bytes(r.read())
    return dest


# ---------------------------------------------------------------- runs and colours


def colour_kind(color: str | None, strike: bool = False) -> str:
    """'red' (supervisor's correction), 'gray' (incorrect, struck out) or 'normal'."""
    if strike:
        return "gray"
    c = (color or "").strip().lower()
    if not re.fullmatch(r"[0-9a-f]{6}", c):
        return "normal"
    r, g, b = int(c[:2], 16), int(c[2:4], 16), int(c[4:], 16)
    if r >= 0x90 and r - max(g, b) >= 0x80:
        return "red"
    if max(r, g, b) - min(r, g, b) <= 0x10 and 0x90 <= min(r, g, b) and max(r, g, b) < 0xFF:
        return "gray"
    return "normal"


def _on(el) -> bool:
    return el is not None and el.get(W + "val") not in ("0", "false", "none")


def _style_colours(z: zipfile.ZipFile) -> dict[str, tuple[str | None, bool]]:
    """{styleId: (colour, strike)} from styles.xml (followed through basedOn)."""
    try:
        root = ET.fromstring(z.read("word/styles.xml"))
    except KeyError:
        return {}
    raw, based = {}, {}
    for st in root.iter(W + "style"):
        sid = st.get(W + "styleId")
        rpr = st.find(W + "rPr")
        col = rpr.find(W + "color") if rpr is not None else None
        raw[sid] = ((col.get(W + "val") if col is not None else None),
                    _on(rpr.find(W + "strike")) if rpr is not None else False)
        b = st.find(W + "basedOn")
        based[sid] = b.get(W + "val") if b is not None else None
    out = {}
    for sid in raw:
        col, strike, cur, seen = None, False, sid, set()
        while cur and cur not in seen:
            seen.add(cur)
            c, s = raw.get(cur, (None, False))
            col = col or c
            strike = strike or s
            cur = based.get(cur)
        out[sid] = (col, strike)
    return out


def _run_text(r) -> str:
    s = ""
    for ch in r:
        tag = ch.tag
        if tag == W + "t":
            s += ch.text or ""
        elif tag == W + "tab":
            s += " "
        elif tag in (W + "br", W + "cr"):
            s += "\n"
        elif tag == W + "noBreakHyphen":
            s += "-"
        elif tag == W + "sym":
            s += " "
    return s


def _paragraph(p, styles) -> list[dict]:
    """Runs of one paragraph: [{"t", "kind", "strike", "va"}] (deleted text skipped)."""
    ppr = p.find(W + "pPr")
    pstyle = ppr.find(W + "pStyle") if ppr is not None else None
    p_col, p_strike = styles.get(pstyle.get(W + "val"), (None, False)) if pstyle is not None else (None, False)
    runs = []
    for r in p.iter(W + "r"):
        t = _run_text(r)
        if not t:
            continue
        rpr = r.find(W + "rPr")
        col, strike, va = p_col, p_strike, None
        if rpr is not None:
            rs = rpr.find(W + "rStyle")
            if rs is not None:
                c, s = styles.get(rs.get(W + "val"), (None, False))
                col, strike = c or col, strike or s
            c = rpr.find(W + "color")
            if c is not None and c.get(W + "val"):
                # 'auto' is rendered black: it overrides a coloured paragraph or character style
                col = None if c.get(W + "val").lower() == "auto" else c.get(W + "val")
            s = rpr.find(W + "strike")
            if s is not None:
                strike = _on(s)
            if _on(rpr.find(W + "dstrike")):
                strike = True
            v = rpr.find(W + "vertAlign")
            if v is not None and v.get(W + "val") in ("subscript", "superscript"):
                va = "sub" if v.get(W + "val") == "subscript" else "sup"
        runs.append({"t": t, "kind": colour_kind(col, strike), "strike": bool(strike), "va": va})
    return runs


def _segments(runs: list[dict]) -> list[tuple[str, str]]:
    """Merge runs into [(kind, text)], sub/superscripts written as markup."""
    out: list[list] = []
    for r in runs:
        t = r["t"].replace(" ", " ").replace(" ", " ").replace(" ", " ")
        if r["va"]:
            t = f"<{r['va']}>{t}</{r['va']}>"
        if out and out[-1][0] == r["kind"]:
            out[-1][1] += t
        else:
            out.append([r["kind"], t])
    # merge sub/sup tags split over adjacent runs: '<sub>a</sub><sub>b</sub>' -> '<sub>ab</sub>'
    return [(k, re.sub(r"</(sub|sup)><\1>", "", t)) for k, t in out]


def _join(segs: list[tuple[str, str]], drop: str) -> str:
    """The text without the `drop` segments. When a dropped segment carried the only
    separator between two words ('with bound' + gray ' X ' + 'Y'), one space is kept,
    so the words on either side do not run together ('with bound Y', not 'with boundY');
    a dropped segment with no space or punctuation at its ends ('Class B' + gray '1' + '2')
    joins its neighbours as written."""
    out = ""
    pending = False
    for k, t in segs:
        if k == drop:
            if t and (re.match(r"[\W_]", t[0]) or re.search(r"[\W_]$", t)):
                pending = True
            continue
        if pending and out and t and re.match(r"\w", out[-1]) and re.match(r"\w", t[0]):
            out += " "
        pending = False
        out += t
    return out


def _texts(segs: list[tuple[str, str]]) -> tuple[str, str]:
    return _join(segs, "gray"), _join(segs, "red")


def _edits(segs: list[tuple[str, str]], cell: int, para: int) -> list[dict]:
    """Gray -> red pairs: maximal stretches of non-normal text (whitespace-only
    normal text between gray and red parts is absorbed), with 40 characters of
    the final text on each side."""
    out = []
    i = 0
    has_normal = any(k == "normal" and t.strip() for k, t in segs)
    while i < len(segs):
        if segs[i][0] == "normal":
            i += 1
            continue
        j = i
        while j + 1 < len(segs) and (segs[j + 1][0] != "normal" or
                                     (not segs[j + 1][1].strip() and j + 2 < len(segs) and segs[j + 2][0] != "normal")):
            j += 1
        part = segs[i:j + 1]
        old = "".join(t for k, t in part if k == "gray")
        new = "".join(t for k, t in part if k == "red")
        before = _join(segs[:i], "gray")[-40:]
        after = _join(segs[j + 1:], "gray")[:40]
        if old.strip() or new.strip():
            typ = "replace" if old.strip() and new.strip() else ("delete" if old.strip() else "insert")
            pos = len(_join(segs[:i], "gray"))
            out.append({"cell": cell, "para": para, "pos": pos, "old": old, "new": new, "before": before, "after": after,
                        "type": typ, "whole": not has_normal, "struck": any(k == "gray" for k, _ in part)})
        i = j + 1
    return out


def _comments(z: zipfile.ZipFile) -> dict[str, dict]:
    """Word comments (word/comments.xml): {id: {"author", "text"}}."""
    try:
        root = ET.fromstring(z.read("word/comments.xml"))
    except KeyError:
        return {}
    out = {}
    for c in root.findall(W + "comment"):
        text = "\n".join(clean(_run_text_all(p)) for p in c.iter(W + "p"))
        out[c.get(W + "id")] = {"author": c.get(W + "author"), "text": text.strip()}
    return out


def _run_text_all(p) -> str:
    return "".join(_run_text(r) for r in p.iter(W + "r"))


def read_table(path: str | Path) -> list[dict]:
    """The checklist's table as raw rows: [{"index", "cells": [[paragraph segments]], "merged": [bool],
    "comments": [{"author", "text"}]}] (the Word comments anchored in the row)."""
    with zipfile.ZipFile(path) as z:
        styles = _style_colours(z)
        comments = _comments(z)
        root = ET.fromstring(z.read("word/document.xml"))
    tbl = root.find(f".//{W}tbl")
    if tbl is None:
        raise ValueError("the checklist has no table")
    rows = []
    for i, tr in enumerate(tbl.findall(W + "tr")):
        cells, merged = [], []
        for tc in tr.findall(W + "tc"):
            vm = tc.find(f"{W}tcPr/{W}vMerge")
            cont = vm is not None and vm.get(W + "val") in (None, "continue")
            merged.append(cont)
            cells.append([_segments(_paragraph(p, styles)) for p in tc.iter(W + "p")])
        ids = []
        for e in tr.iter():
            if e.tag in (W + "commentRangeStart", W + "commentReference") and e.get(W + "id") not in ids:
                ids.append(e.get(W + "id"))
        rows.append({"index": i, "cells": cells, "merged": merged,
                     "comments": [comments[k] for k in ids if k in comments]})
    return rows


# ---------------------------------------------------------------- text helpers

PDB = r"[0-9][A-Za-z0-9]{3}"
PDB_RE = re.compile(rf"(?<![A-Za-z0-9])({PDB})(?![A-Za-z0-9])")
ANG = r"(?:Å|Å|&Aring;|Angstroms?|A(?![A-Za-z]))"
RES = rf"(\d{{1,2}}(?:\.\d{{1,3}})?|#\.##)\s*{ANG}"


def is_pdb(tok: str) -> bool:
    return bool(re.fullmatch(PDB, tok)) and bool(re.search(r"[A-Za-z]", tok))


def pdbs_in(text: str) -> list[str]:
    return [m.upper() for m in PDB_RE.findall(text or "") if is_pdb(m)]


def clean(s: str) -> str:
    s = (s or "").replace(" ", " ").replace("​", "").replace("﻿", "")
    s = s.replace("Å", "Å").replace("&Aring;", "Å")
    return re.sub(r"[ \t]+", " ", s).strip()


def plain(s: str | None) -> str:
    """Markup-free, whitespace-collapsed text (for comparing)."""
    s = html.unescape(re.sub(r"<[^>]+>", "", s or ""))
    return clean(s)


def _lines(paras: list[str]) -> list[str]:
    out = []
    for p in paras:
        for ln in p.split("\n"):
            out.append(clean(ln))
    return out


# ---------------------------------------------------------------- entry text

METHOD_WORDS = re.compile(r"cryo[\s-]?em|cryoem|x-?ray|diffraction|\bnmr\b|electron|micro-?ed|neutron|"
                          r"crystallograph|tomograph|\bem structure|solid[- ]state|diffusion|xfel|serial femto|\bsfx\b|"
                          r"crystal structure", re.I)
HEADER_END = re.compile(rf"^(?P<lead>.*?)[\s,]*{RES}\s*[:.,]?\s*(?P<note>\([^()]*\))?\s*[:.]?\s*$")
REL_STD = re.compile(rf"^(?P<what>.*?)[\s,]*{RES}\s*[:;]\s*(?P<pdb>{PDB})(?P<note>.*)$")
REL_INV = re.compile(rf"^(?P<what>.*?)\s*:\s*{RES}\s*,\s*(?P<pdb>{PDB})(?P<note>.*)$")
REL_NORES = re.compile(rf"^(?P<what>.*\S)\s*:\s*(?P<pdb>{PDB})(?P<note>\s*(?:\([^()]*\))?\s*)$")
HOST = re.compile(r"\(\s*expressed\s+in\s*:?\s*(?P<host>[^()]*(?:\([^()]*\)[^()]*)*)\)\s*,?\s*$", re.I)
DOMAIN = re.compile(r"(?:^|\s)(?P<dom>[EBAV])\s*,?\s*$")
SEPARATOR = re.compile(r"^[-—–_=~*]{5,}")
SPECIES_LIKE = re.compile(r"^(?:[A-Z][a-z]+\.?(?:\s+(?:sp\.|[a-z][a-z.-]+|[A-Z]{1,5}\d*))*|[A-Z]\.\s*[a-z]+)\b")


def is_method_line(s: str) -> bool:
    return bool(METHOD_WORDS.search(s)) and not re.search(RES, s) and len(s.split()) <= 8 and not pdbs_in(s)


def related_line(s: str) -> dict | None:
    """'<what differs>, 3.52 Å: 9ABC' (also '...: 3.52 Å, 9ABC' and '...: 9ABC')."""
    for rx, has_res in ((REL_STD, True), (REL_INV, True), (REL_NORES, False)):
        m = rx.match(s)
        if m and is_pdb(m.group("pdb")):
            note = clean(m.group("note"))
            if note and not re.fullmatch(r"(\([^()]*\)|[A-Z]{2,4}|[.,;]|\*+.*)", note) and has_res is False:
                continue
            what = clean(m.group("what")).rstrip(",:; ")
            return {"what": what, "res": m.group(2) if has_res else None,
                    "pdb": m.group("pdb").upper(), "note": note.strip(" .,;") or None}
    return None


def split_header(s: str) -> dict | None:
    """'Name: Species  E  (expressed in Host), 3.10 Å' -> its fields (None if it is not one)."""
    s = clean(s)
    if not s:
        return None
    res = note = None
    m = HEADER_END.match(s)
    lead = s
    if m and m.group("lead").strip():
        lead, res, note = m.group("lead"), m.group(2), m.group("note")
    lead = lead.rstrip(" ,:")
    host = None
    hm = HOST.search(lead)
    if hm:
        host = clean(hm.group("host"))
        lead = lead[:hm.start()].rstrip(" ,")
    dom = None
    dm = DOMAIN.search(lead)
    if dm:
        dom = dm.group("dom")
        lead = lead[:dm.start()].rstrip(" ,")
    sep = None
    if ": " in lead or lead.endswith(":"):
        name, species = lead.rsplit(":", 1)
        sep = "colon"
    elif ", " in lead and (host or dom or res):
        name, species = lead.rsplit(", ", 1)
        if not SPECIES_LIKE.match(species.strip()):
            return None
        sep = "comma"
    else:
        return None
    name, species = clean(name).rstrip(" ,"), clean(species).strip(" ,")
    if not name or not species or not (res or host or dom):
        return None
    if len(species.split()) > 9:
        return None
    return {"name": name, "species": species, "domain": dom, "host": host, "resolution": res,
            "resNote": clean(note).strip("()") if note else None, "sep": sep}


def _join_split_lines(lines: list[str]) -> list[str]:
    """A header broken over paragraphs ('... (expressed in HEK293 cells),' / '2.53 Å')."""
    out: list[str] = []
    for ln in lines:
        prev = next((k for k in range(len(out) - 1, -1, -1) if out[k]), None)
        if ln and prev is not None and (out[prev].endswith(",") or out[prev].endswith("(")) and \
                re.match(rf"^({RES}|\(expressed\b|[EBAV]\s*\(|[EBAV]\s*,)", ln) and \
                not related_line(out[prev]) and "Å" not in out[prev]:
            out[prev] = clean(out[prev] + " " + ln)
            for k in range(prev + 1, len(out)):
                out[k] = ""
            out.append("")
            continue
        if prev is not None and re.match(rf"^,\s*{RES}\s*[:;]\s*{PDB}\b", ln) and out[prev] and \
                not related_line(out[prev]) and not split_header(out[prev]) and not is_method_line(out[prev]):
            # a related line broken over two paragraphs: 'with bound X' / ', 3.56 Å: 9ABC'
            out[prev] = clean(out[prev] + ln)
            out.append("")
            continue
        if ln.startswith(": ") and prev is not None and ":" not in out[prev] and not METHOD_WORDS.search(out[prev]):
            out[prev] = clean(out[prev] + ln)
            out.append("")
            continue
        out.append(ln)
    return out


def parse_entry(paras: list[str], main_pdb: str | None = None) -> dict:
    """Entries written in the 'Title for mpstruc' cell.

    Returns {"entries": [entry], "masterLine": str|None, "preamble": [lines], "notes": [lines]};
    each entry {"pdb", "name", "species", "domain", "host", "resolution", "resNote",
    "method", "methods", "related": [{"what", "res", "pdb", "note", "method"}], "notes", "lines"}.
    The first entry is the main PDB's; later ones (after a '-----' line, or a
    second header) take the PDB named on the label line just before them."""
    lines = _join_split_lines(_lines(paras))
    out = {"entries": [], "masterLine": None, "preamble": [], "notes": []}
    cur = None
    label: str | None = None
    aside = False      # inside a '// ... //' note
    existing = False   # after 'In mpstruc-': the lines of entries already listed
    for ln in lines:
        if not ln:
            continue
        # Curators' asides: '//...//' notes and, after 'In mpstruc-', copies of entries
        # already listed. Neither belongs to this row's entry.
        if aside or ln.startswith("//"):
            aside = not ("//" in ln[2:] if ln.startswith("//") and not aside else "//" in ln)
            out["notes"].append(ln)
            continue
        if existing or re.match(r"(?i)^in\s+mpstruc\s*[-:–—]*\s*$", ln):
            existing = True
            out["notes"].append(ln)
            continue
        if SEPARATOR.match(ln):
            cur = None
            continue
        # A leading 'XXXX: ...' line: the family master's own entry (or the main PDB's label).
        m = re.match(rf"^({PDB})\s*:\s*(.+)$", ln)
        if m and is_pdb(m.group(1)):
            code = m.group(1).upper()
            hdr = split_header(m.group(2))
            if hdr and code != (main_pdb or "").upper() and not related_line(ln):
                if not out["entries"] and out["masterLine"] is None:
                    out["masterLine"] = ln
                    continue
                if out["entries"]:
                    # 'XXXX: Name: Species, 1.80 Å' after the main entry: another (often an
                    # already listed) entry; its lines are its own, not the main PDB's
                    cur = {"pdb": code, **hdr, "method": None, "methods": [], "related": [], "notes": [],
                           "lines": [ln], "labelled": True}
                    out["entries"].append(cur)
                    label = None
                    continue
            elif hdr and code == (main_pdb or "").upper():
                ln = m.group(2)
            elif not hdr and not related_line(ln):
                label = code
                (cur["notes"] if cur else out["preamble"]).append(ln)
                continue
        if not out["entries"] and main_pdb:
            # 'Name: Species (expressed in X), 2.80 Å 9ABC' with the main PDB written after it
            m = re.match(rf"^(.*{ANG})\s*[:,]?\s*({PDB})\s*$", ln)
            if m and m.group(2).upper() == main_pdb.upper() and split_header(m.group(1)):
                ln = m.group(1)
        rel = related_line(ln)
        hdr = split_header(ln)
        if hdr and rel and cur is None and not out["entries"]:
            # 'Name: Species (expressed in X), 2.80 Å: 9ABC' written as a header
            hdr = split_header(ln[:ln.rfind(":")])
            rel = None if hdr else rel
        if hdr and not rel and (cur is None or cur["method"]):
            pdb = (main_pdb or None) if not out["entries"] else label
            cur = {"pdb": (pdb or "").upper() or None, **hdr, "method": None, "methods": [],
                   "related": [], "notes": [], "lines": [ln]}
            out["entries"].append(cur)
            label = None
            continue
        if cur is None:
            if pdbs_in(ln) and len(pdbs_in(ln)) == len(ln.replace(",", " ").replace("and", " ").split()) or \
                    re.fullmatch(rf"({PDB})(\s*[,;]?\s*(and\s+)?{PDB})*\.?", ln):
                codes = pdbs_in(ln)
                if len(codes) == 1:
                    label = codes[0]
            out["preamble"].append(ln)
            continue
        cur["lines"].append(ln)
        if is_method_line(ln):
            cur["methods"].append(ln)
            if cur["method"] is None:
                cur["method"] = ln
            continue
        if rel:
            if main_pdb and rel["pdb"] == main_pdb.upper() and cur is out["entries"][0]:
                cur["notes"].append(ln)   # the main PDB is not its own related line
                continue
            rel["method"] = cur["methods"][-1] if len(cur["methods"]) > 1 else None
            cur["related"].append(rel)
            continue
        # a lone PDB list ('9ABC, 9ABD and 9ABE') or a label for the next entry
        codes = pdbs_in(ln)
        if codes and re.fullmatch(rf"[\s,;.]*(({PDB})[\s,;.]*(and\s+)?)+", ln):
            if len(codes) == 1:
                label = codes[0]
            cur["notes"].append(ln)
            continue
        m = re.match(rf"^({PDB})\s*:", ln)
        if m and is_pdb(m.group(1)):
            label = m.group(1).upper()
        cur["notes"].append(ln)
    return out


def entry_is_clean(e: dict | None) -> bool:
    """A usable entry: name, species and resolution (or an NMR method); the method line may be missing."""
    if not e:
        return False
    nmr = bool(e.get("method") and re.search(r"nmr", e["method"], re.I))
    return bool(e.get("name") and e.get("species") and (e.get("resolution") or nmr))


# ---------------------------------------------------------------- the other columns

STATUS = re.compile(r"\b(?:read(?:y)?|ok)\s+(?:for|to)\s+(?:an?\s+)?up-?load", re.I)


def find_status(cells_final: list[list[str]], cells_segs: list[list[list]]) -> dict:
    """'Ready for upload' / 'Ready to upload' / 'Ok for upload' anywhere in the row,
    in any colour or case, and not struck out."""
    found = []
    for c, paras in enumerate(cells_final):
        for p in paras:
            for m in STATUS.finditer(p):
                pre = p[max(0, m.start() - 12):m.start()].lower()
                if re.search(r"\bnot\s*$|\bno\s*$", pre):
                    continue
                found.append((c, m.group(0)))
    struck = []
    for c, paras in enumerate(cells_segs):
        for segs in paras:
            gray = "".join(t for k, t in segs if k == "gray")
            if STATUS.search(gray):
                struck.append(c)
    red = []
    for c, paras in enumerate(cells_segs):
        for segs in paras:
            for k, t in segs:
                if k == "red" and STATUS.search(t):
                    red.append(c)
    kind = None
    if found:
        texts = " ".join(t.lower() for _, t in found)
        kind = "ok" if "ok" in texts and "ready" not in texts and "read " not in texts else "ready"
    return {"ready": bool(found), "kind": kind, "red": bool(red), "cells": sorted({c for c, _ in found}),
            "texts": sorted({t for _, t in found}), "struckOut": bool(struck) and not found}


FAMILY_MAP = (("alpha", "Alpha-helical transmembrane"), ("beta", "Beta-barrel transmembrane"),
              ("monotopic", "Monotopic"), ("bitopic", "Bitopic"))
KEY_LINE = re.compile(r"^(family|subfamily|pubmed id|parent\s*:|not\s+(a\s+)?unique|unique|no\s+family\s+master)\b", re.I)


def norm_family(s: str | None) -> str | None:
    s = (s or "").lower()
    for k, v in FAMILY_MAP:
        if k in s:
            return v
    return None


def _meta_lines(paras: list[str]) -> list[str]:
    """Column 3 as one label per line: labels run together on one line
    ('Family: X Subfamily: Y', '...Ion-Selective Unique, family master:') are split."""
    text = "\n".join(_lines(paras))
    text = re.sub(r"(?i)sub\s*-?\s*family\s*:?", "\nSubfamily: ", text)
    text = re.sub(r"(?i)(?<![A-Za-z])family\s*:", "\nFamily:", text)
    text = re.sub(r"(?i)\bpub\s*med(?:\s*id)?\s*:?", "\nPubMed ID: ", text)
    text = re.sub(r"(?i)\bparent\s*:", "\nParent:", text)
    text = re.sub(r"(?i)(?<=\S)(?<!not)(?<!not a)(?<!no)(?<!,)\s+(?=(?:no\s+family\s+master:?\s*)?"
                  r"(?:not\s+(?:a\s+)?)?unique\b)", "\n", text)
    text = re.sub(r"(?i)(?<=\S)\s+(?=sort\s+(?:after|before|below)\b)", "\n", text)
    return [clean(x) for x in text.split("\n") if clean(x)]


def parse_meta(paras: list[str]) -> dict:
    """Family, subfamily, master, PubMed, sort-after and comments from column 3."""
    lines = _meta_lines(paras)
    out = {"family": None, "familyRaw": None, "subfamily": None, "master": None, "masterRaw": None,
           "pubmed": None, "sort": None, "comments": []}

    def value_after(k: int) -> tuple[str | None, int]:
        if k + 1 < len(lines) and not KEY_LINE.match(lines[k + 1]) and not STATUS.search(lines[k + 1]) \
                and not re.match(r"(?i)(parent|sort)\b", lines[k + 1]):
            return lines[k + 1], k + 1
        return None, k

    used: set[int] = set()
    fam_at = None
    for i, ln in enumerate(lines):
        if i in used:
            continue
        low = ln.lower()
        m = re.match(r"^family\s*:\s*(.*)$", ln, re.I)
        if m:
            v = m.group(1).strip()
            if not v:
                v, j = value_after(i)
                used.add(j)
            codes = pdbs_in(v or "")
            if codes and out["master"] in (None, "not-unique") and not norm_family(v):
                out["master"], out["masterRaw"] = codes[0], ln
            elif out["familyRaw"] is None:
                out["familyRaw"], out["family"], fam_at = v, norm_family(v), i
            used.add(i)
            continue
        m = re.match(r"^subfamily\s*:\s*(.*)$", ln, re.I)
        if m and out["subfamily"] is None:
            v = m.group(1).strip()
            if not v:
                v, j = value_after(i)
                used.add(j)
            out["subfamily"] = clean(v) if v else None
            used.add(i)
            continue
        m = re.match(r"^pubmed id:\s*(\d*)", ln, re.I)
        if m and out["pubmed"] is None:
            v = m.group(1)
            if not v:
                nv, j = value_after(i)
                if nv and re.fullmatch(r"\d{6,9}", nv.strip()):
                    v = nv.strip()
                    used.add(j)
            out["pubmed"] = v or None
            used.add(i)
            continue
        sm = re.search(rf"(sort\s+(after|before|below)|list(?:ed)?\s+(?:it\s+)?(below|after)|add\s+(?:it\s+)?(below|after)|"
                       rf"right\s+(after|below)|put\s+(?:it|this)\s+(under))\s*:?\s*(?:the\s+)?(?:[^0-9(]*\()?({PDB})", ln, re.I)
        if sm and out["sort"] is None and is_pdb(sm.group(7)):
            rel = next(g for g in sm.groups()[1:6] if g)
            out["sort"] = {"rel": "before" if rel.lower() == "before" else "after", "pdb": sm.group(7).upper()}
        m = re.match(r"^parent\s*:\s*(.*)$", ln, re.I)
        if m and out["masterRaw"] is None:
            codes = pdbs_in(m.group(1))
            out["masterRaw"] = ln
            out["master"] = codes[0] if codes else "unique"
            used.add(i)
            continue
        if re.search(r"\bunique\b|family\s+master", low) and out["masterRaw"] is None:
            used.add(i)
            out["masterRaw"] = ln
            body = re.sub(r"(?i)\b(sort|list|add|put|upload)\b.*", "", ln)
            codes = pdbs_in(body)
            negated = bool(re.search(r"\bnot\s+(a\s+)?unique|non-?unique", low))
            if codes and (negated or "master" in low) and not re.search(r"\bno\s+family\s+master", low):
                out["master"] = codes[0]
            elif negated or (re.match(r"(?i)^family master\s*:?\s*$", ln)):
                nv, j = value_after(i)
                codes = pdbs_in(nv or "")
                if codes:
                    used.add(j)
                out["master"] = codes[0] if codes else ("not-unique" if negated else "unique")
            else:
                out["master"] = "unique"
            continue
        if not STATUS.search(ln):
            out["comments"].append(ln)
    # A family or subfamily written without its label ('Alpha-Helical' / 'Type IV Secretion Systems').
    if out["familyRaw"] is None:
        for k, ln in enumerate(out["comments"]):
            if norm_family(ln) and len(ln.split()) <= 3:
                out["familyRaw"], out["family"] = ln, norm_family(ln)
                rest = out["comments"][k + 1:]
                if out["subfamily"] is None and rest and len(rest[0].split()) <= 8 and not pdbs_in(rest[0]):
                    out["subfamily"] = rest[0]
                    rest = rest[1:]
                out["comments"] = out["comments"][:k] + rest
                break
    if out["subfamily"] is None:
        for k, ln in enumerate(out["comments"]):
            if re.search(r"(?i)G protein-coupled receptors?:|channels?:|transporters?\b", ln) and len(ln.split()) <= 8:
                out["subfamily"] = ln
                del out["comments"][k]
                break
    if out["subfamily"]:
        out["subfamily"] = clean(re.sub(r"<[^>]+>", "", out["subfamily"])) or None
    return out


def parse_col0(paras: list[str]) -> dict:
    text = [ln for ln in _lines(paras) if ln]
    no = curator = date = None
    for ln in text:
        if no is None and re.fullmatch(r"\d{1,5}", ln):
            no = int(ln)
            continue
        m = re.match(r"^([A-Za-z][A-Za-z .]*?)\s*(\d{1,2}[./]\d{1,2}[./]\d{2,4})?\s*(✔️|✔|✅|❌)?\s*$", ln)
        if m and curator is None and not STATUS.search(ln) and len(ln) < 30:
            curator = m.group(1).strip(" .") or None
            date = date or m.group(2)
            continue
        dm = re.search(r"\d{1,2}[./]\d{1,2}[./]\d{2,4}", ln)
        if dm and date is None:
            date = dm.group(0)
    return {"no": no, "curator": curator, "date": date,
            "checked": any("✔" in ln or "✅" in ln for ln in text), "crossed": any("❌" in ln for ln in text)}


# ---------------------------------------------------------------- supervisor's decisions outside the labels

UNIQUE_DECISION = re.compile(rf"\b(?:make|list|keep|treat)\b(?P<what>[^.?!]*?)\b(?:as\s+)?(?:an?\s+)?unique(?:\s+(?:proteins?|"
                             rf"family\s+masters?|entr(?:y|ies)))?\b", re.I)
MASTER_DECISION = re.compile(rf"\bnot\s*(?:a\s+)?unique\b[^.?!]*?\bfamily\s+master\s*(?:is|:)?\s*(?P<pdb>{PDB})", re.I)


def decisions(text: str, main_pdb: str | None) -> str | None:
    """A master decision written as a sentence: 'let's make 9ABC (as) a unique protein' -> 'unique'
    (when it names the main PDB or no PDB), 'Not unique, family master: 9XYZ' -> '9XYZ'."""
    for m in MASTER_DECISION.finditer(text or ""):
        if is_pdb(m.group("pdb")) and m.group("pdb").upper() != (main_pdb or "").upper():
            return m.group("pdb").upper()
    for m in UNIQUE_DECISION.finditer(text or ""):
        if re.search(r"(?i)\bnot\b|n't\b|\bno\b", m.group("what")):
            continue
        named = pdbs_in(m.group("what"))
        if not named or (main_pdb and main_pdb.upper() in named):
            return "unique"
    return None


def red_decision(cells: list[list[list]], main_pdb: str | None) -> str | None:
    """The supervisor's red master decision in the entry or meta column, if any."""
    for c in cells[2:4]:
        for segs in c:
            red = " ".join(t for k, t in segs if k == "red")
            d = decisions(plain(red), main_pdb)
            if d:
                return d
    return None


def comment_decisions(raw: list[dict]) -> dict[str, str]:
    """{PDB: 'unique'} from Word comments that decide 'list 9ABC and 9ABD as unique proteins'."""
    out = {}
    for r in raw:
        for c in r.get("comments") or []:
            for m in UNIQUE_DECISION.finditer(c["text"]):
                for code in pdbs_in(m.group("what")):
                    out[code] = "unique"
    return out


# ---------------------------------------------------------------- rows

def parse_rows(path: str | Path) -> list[dict]:
    raw = read_table(path)
    by_comment = comment_decisions(raw)
    rows = []
    prev0 = None
    for r in raw[1:]:  # row 0 is the header
        cells = r["cells"]
        while len(cells) < 4:
            cells.append([])
            r["merged"].append(False)
        if all(r["merged"]):
            rows.append({"index": r["index"], "mergedInto": r["index"] - 1, "empty": True})
            continue
        final = [[_texts(segs)[0] for segs in c] for c in cells]
        original = [[_texts(segs)[1] for segs in c] for c in cells]
        edits = [e for ci, c in enumerate(cells) for pi, segs in enumerate(c) for e in _edits(segs, ci, pi)]
        c0 = parse_col0(final[0]) if not r["merged"][0] else dict(prev0 or {}, inherited=True)
        if not r["merged"][0]:
            prev0 = c0
        main = pdbs_in(" ".join(final[1]))
        main_pdb = main[0] if main else None
        status = find_status(final, cells)
        entry = parse_entry(final[2], main_pdb)
        entry_orig = parse_entry(original[2], main_pdb)
        meta = parse_meta(final[3])
        meta_orig = parse_meta(original[3])
        row = {
            "index": r["index"], **{k: c0.get(k) for k in ("no", "curator", "date", "checked", "crossed")},
            "col0Merged": r["merged"][0], "status": status, "reviewed": status["ready"],
            "mainPdb": main_pdb, "otherPdbsCol1": main[1:],
            "mainStruck": bool(cells[1]) and not main and bool(pdbs_in(" ".join(original[1]))),
            **{k: meta[k] for k in ("family", "familyRaw", "subfamily", "master", "masterRaw", "pubmed", "sort",
                                    "comments")},
            "entry": entry["entries"][0] if entry["entries"] else None,
            "extraEntries": entry["entries"][1:], "masterLine": entry["masterLine"],
            "preamble": entry["preamble"],
            "original": {"entry": entry_orig["entries"][0] if entry_orig["entries"] else None,
                         "family": meta_orig["family"], "subfamily": meta_orig["subfamily"],
                         "master": meta_orig["master"], "mainPdb": (pdbs_in(" ".join(original[1])) or [None])[0]},
            "text": {"final": final, "original": original},
            "edits": edits,
            "empty": not any(p.strip() for c in final[1:] for p in c),
        }
        # The supervisor's decisions written outside the labelled fields win over the label
        # ('Family master: 9XYZ (let's make 9ABC a unique protein)'); they are listed for review.
        row["wordComments"] = r.get("comments") or []
        d = red_decision(cells, main_pdb)
        src = "red" if d else None
        if not d and main_pdb in by_comment:
            d, src = by_comment[main_pdb], "comment"
        if d and d != row["master"]:
            row["masterLabelled"] = row["master"]
            row["master"] = d
            row["masterOverride"] = src
        row["clean"] = entry_is_clean(row["entry"])
        rows.append(row)
    # exact duplicates of an earlier row (same PDB and the same final entry text)
    seen = {}
    for row in rows:
        if row.get("empty") or "text" not in row:
            continue
        key = (row["mainPdb"], "\n".join(row["text"]["final"][2]).strip())
        if row["mainPdb"] and key in seen:
            row["duplicateOf"] = seen[key]
        else:
            seen.setdefault(key, row["index"])
    return rows


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_rows(path: str | Path | None = None, refresh: bool = False) -> list[dict]:
    """Parsed rows, cached in cache/template/rows.json (keyed by the file's SHA-256)."""
    docx = find_docx(path)
    sha = _sha256(docx)
    if ROWS_JSON.exists() and not refresh:
        doc = json.loads(ROWS_JSON.read_text(encoding="utf-8"))
        if doc.get("sha256") == sha and doc.get("version") == PARSER_VERSION:
            return doc["rows"]
    rows = parse_rows(docx)
    ROWS_JSON.parent.mkdir(parents=True, exist_ok=True)
    ROWS_JSON.write_text(json.dumps({"sha256": sha, "version": PARSER_VERSION, "rows": rows}, ensure_ascii=False),
                         encoding="utf-8")
    return rows


def real_rows(rows: list[dict]) -> list[dict]:
    return [r for r in rows if not r.get("empty") and "text" in r]


def reviewed_rows(rows: list[dict]) -> list[dict]:
    """Supervisor-reviewed rows: a non-struck 'ready' status, a main PDB, and not a duplicate."""
    return [r for r in real_rows(rows) if r["reviewed"] and r["mainPdb"] and not r.get("duplicateOf")]


# ---------------------------------------------------------------- train / held-out split

def protein_key(name: str | None) -> str:
    """The protein a name is about: its words before the first condition ('Protein X, apo form' -> 'protein x')."""
    s = plain(name).lower()
    s = re.split(r",| with | in complex| bound | in (?:the |an? )?\w+ (?:state|form|conformation)| - | apo\b", s)[0]
    s = re.sub(r"\([^)]*\)", " ", s)
    words = re.findall(r"[a-z0-9]+", s)
    return " ".join(words[:4])


def split_rows(rows: list[dict], share: float = HELDOUT_SHARE, official_master: dict[str, str] | None = None,
               uniprots: dict[str, set[str]] | None = None, max_uniprot_rows: int = 5) -> dict[int, str]:
    """Deterministic TRAIN/HELD-OUT split of the reviewed rows by row family:
    rows that share a PDB, a family master (as the row writes it, or the official
    mpstruc master of any of its PDBs: `official_master`), a UniProt accession of
    the main PDB (`uniprots`; accessions in more than `max_uniprot_rows` rows are
    helpers such as G proteins and antibodies and do not count) or a subfamily +
    protein stay together. Families are ordered by a hash of their smallest key and
    filled into held-out until it holds `share` of the rows."""
    rev = reviewed_rows(rows)
    official_master = official_master or {}
    uniprots = uniprots or {}
    acc_rows = Counter(a for r in rev for a in uniprots.get(r["mainPdb"], ()))
    parent = {}

    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[max(ra, rb)] = min(ra, rb)

    for r in rev:
        me = f"row:{r['index']}"
        find(me)
        keys = {f"pdb:{r['mainPdb']}"}
        e = r.get("entry") or {}
        keys |= {f"pdb:{x['pdb']}" for x in e.get("related") or []}
        if r.get("master") and r["master"] not in ("unique", "not-unique"):
            keys.add(f"pdb:{r['master']}")
        if r.get("pubmed"):
            keys.add(f"pm:{r['pubmed']}")
        keys |= {f"pdb:{official_master[k[4:]]}" for k in list(keys) if k[4:] in official_master}
        keys |= {f"up:{a}" for a in uniprots.get(r["mainPdb"], ()) if acc_rows[a] <= max_uniprot_rows}
        pk = protein_key(e.get("name"))
        if pk:
            keys.add(f"prot:{(r.get('subfamily') or '').lower()}|{pk}")
        for k in keys:
            union(me, k)
    fams: dict[str, list[int]] = {}
    for r in rev:
        fams.setdefault(find(f"row:{r['index']}"), []).append(r["index"])
    order = sorted(fams.values(), key=lambda ix: hashlib.sha1(f"mpstruc-template:{min(ix)}".encode()).hexdigest())
    target = round(share * len(rev))
    out, n = {}, 0
    for ix in order:
        side = "heldout" if n < target and n + len(ix) <= target + 2 else "train"
        if side == "heldout":
            n += len(ix)
        for i in ix:
            out[i] = side
    return out


def split_links(rows: list[dict]) -> tuple[dict[str, str], dict[str, set[str]]]:
    """What ties rows together beyond their own text: each PDB's official family master in the
    mpstruc snapshot (parents, daughters and related structures) and the main PDBs' UniProt
    accessions (cached RCSB data). Either is left empty when it cannot be read."""
    official: dict[str, str] = {}
    try:
        from .model import load as load_db
        from .report import source_xml
        db = load_db(source_xml())
        for g in db.groups:
            for sg in g.subgroups:
                for p in sg.parents:
                    for e in [p] + list(p.daughters):
                        master = (e.masterProteinPdbCode or p.pdbCode).upper()
                        for code in [e.pdbCode] + [x.pdb for x in e.related]:
                            official.setdefault(code.upper(), master)
    except Exception as err:  # no snapshot: the row's own text only
        print(f"template: official masters not read ({err})", file=sys.stderr)
    ups: dict[str, set[str]] = {}
    try:
        from . import rcsb
        mains = sorted({r["mainPdb"] for r in reviewed_rows(rows)})
        for code, d in rcsb.entry_details(mains).items():
            ups[code] = {u for e in (d or {}).get("polymer_entities") or []
                         for u in (e.get("rcsb_polymer_entity_container_identifiers") or {}).get("uniprot_ids") or []}
    except Exception as err:
        print(f"template: UniProt accessions not read ({err})", file=sys.stderr)
    return official, ups


def load_split(rows: list[dict] | None = None, refresh: bool = False) -> dict[int, str]:
    """The frozen split (cache/template/split.json); made on first use and never changed after,
    so later rows (a newer checklist) go to TRAIN unless the split is remade with refresh=True."""
    if SPLIT_JSON.exists() and not refresh:
        doc = json.loads(SPLIT_JSON.read_text(encoding="utf-8"))
        split = {int(k): v for k, v in doc["split"].items()}
        if rows is not None:
            for r in reviewed_rows(rows):
                split.setdefault(r["index"], "train")
        return split
    rows = rows if rows is not None else load_rows()
    official, ups = split_links(rows)
    split = split_rows(rows, official_master=official, uniprots=ups)
    SPLIT_JSON.parent.mkdir(parents=True, exist_ok=True)
    SPLIT_JSON.write_text(json.dumps({"share": HELDOUT_SHARE, "made": "split_rows v2 (official masters, UniProt)",
                                      "split": {str(k): v for k, v in sorted(split.items())}}, indent=0),
                          encoding="utf-8")
    return split


# ---------------------------------------------------------------- counts

def coverage(rows: list[dict]) -> dict:
    real = real_rows(rows)
    rev = reviewed_rows(rows)
    st = Counter()
    for r in real:
        s = r["status"]
        if s["ready"]:
            st["ready (any)"] += 1
            st["ready, red"] += s["red"]
            st["ready, not red"] += not s["red"]
            st["'Ok for upload' only"] += s["kind"] == "ok"
            st["status in column 0"] += 0 in s["cells"]
        if s["struckOut"]:
            st["status struck out (not counted)"] += 1
    with_text = [r for r in real if any(p.strip() for p in r["text"]["final"][2])]
    return {
        "table rows (without header)": len(rows),
        "merged/empty rows": sum(1 for r in rows if r.get("empty")),
        "rows with content": len(real),
        "rows with entry text": len(with_text),
        "rows with a clean final entry": sum(r["clean"] for r in real),
        "duplicate rows": sum(1 for r in real if r.get("duplicateOf")),
        "rows with any edit (red or gray)": sum(1 for r in real if r["edits"]),
        "edits": sum(len(r["edits"]) for r in real),
        **st,
        "reviewed rows (ready, with main PDB, not duplicate)": len(rev),
        "reviewed rows with a clean final entry": sum(r["clean"] for r in rev),
        "reviewed rows with a method line": sum(1 for r in rev if (r["entry"] or {}).get("method")),
        "reviewed rows with master line": sum(1 for r in rev if r.get("masterLine")),
        "reviewed rows with several entries": sum(1 for r in rev if r.get("extraEntries")),
    }


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(prog="python -m mpstruc.template")
    sub = ap.add_subparsers(dest="cmd")
    p = sub.add_parser("parse")
    p.add_argument("--docx")
    p.add_argument("--resplit", action="store_true", help="remake the frozen train/held-out split")
    c = sub.add_parser("check")
    c.add_argument("n", nargs="?", type=int, default=15)
    c.add_argument("--seed", type=int, default=7)
    d = sub.add_parser("download")
    d.add_argument("url")
    args = ap.parse_args(argv)
    if args.cmd == "download":
        print(download(args.url))
        return
    rows = load_rows(getattr(args, "docx", None), refresh=args.cmd == "parse")
    if args.cmd == "check":
        # Local hand check only: prints the checklist's own text, never put it in a commit.
        rev = reviewed_rows(rows)
        for r in random.Random(args.seed).sample(rev, min(args.n, len(rev))):
            e = r["entry"] or {}
            print(f"--- row {r['index']} ({r['mainPdb']}) clean={r['clean']}")
            print("  final:", " | ".join(p for p in r["text"]["final"][2] if p.strip())[:600])
            print("  parsed:", json.dumps({k: e.get(k) for k in ("name", "species", "domain", "host", "resolution",
                                                                   "method")}, ensure_ascii=False))
            for x in e.get("related") or []:
                print("    rel:", json.dumps(x, ensure_ascii=False))
            print("  meta:", r["family"], "|", r["subfamily"], "|", r["master"], "|", r["pubmed"], "|", r["sort"])
        return
    split = load_split(rows, refresh=getattr(args, "resplit", False))
    for k, v in coverage(rows).items():
        print(f"{k}: {v}")
    print("split:", dict(Counter(split.values())))


if __name__ == "__main__":
    main(sys.argv[1:])
