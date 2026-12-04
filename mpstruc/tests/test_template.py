"""The curators' checklist reader (mpstruc/template.py) and its evaluation helpers.

All examples are invented: the real checklist is private and never committed."""
import io
import zipfile

from mpstruc import template as t
from mpstruc import template_eval as te

W_NS = 'xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main"'


def run(text, color=None, strike=False, va=None):
    rpr = ""
    if color:
        rpr += f'<w:color w:val="{color}"/>'
    if strike:
        rpr += '<w:strike w:val="1"/>'
    if va:
        rpr += f'<w:vertAlign w:val="{va}"/>'
    return f'<w:r><w:rPr>{rpr}</w:rPr><w:t xml:space="preserve">{text}</w:t></w:r>'


def para(*runs):
    return "<w:p>" + "".join(runs) + "</w:p>"


def cell(*paras, merge=None):
    tcpr = f'<w:tcPr><w:vMerge w:val="{merge}"/></w:tcPr>' if merge == "restart" else \
        ('<w:tcPr><w:vMerge/></w:tcPr>' if merge == "continue" else "")
    return "<w:tc>" + tcpr + "".join(paras or [para()]) + "</w:tc>"


def make_docx(rows, styles=None, comments=None):
    body = "<w:tbl>" + "".join("<w:tr>" + "".join(r) + "</w:tr>" for r in rows) + "</w:tbl>"
    xml = f'<?xml version="1.0" encoding="UTF-8"?><w:document {W_NS}><w:body>{body}</w:body></w:document>'
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as z:
        z.writestr("word/document.xml", xml)
        if styles:
            z.writestr("word/styles.xml", f'<?xml version="1.0" encoding="UTF-8"?><w:styles {W_NS}>{styles}</w:styles>')
        if comments:
            z.writestr("word/comments.xml",
                       f'<?xml version="1.0" encoding="UTF-8"?><w:comments {W_NS}>{comments}</w:comments>')
    buf.seek(0)
    return buf


HEADER_ROW = [cell(para(run("No"))), cell(para(run("Main PDB"))), cell(para(run("Title for mpstruc"))),
              cell(para(run("Comments", "FF0000")))]


def example_rows():
    corrected = [
        cell(para(run("12")), para(run("Ann")), para(run("1/2/26")), para(run("✔️"))),
        cell(para(run("9ZZA"))),
        cell(para(run("9ZZ0: Widget pump, apo form: Homo sapiens  E  (expressed in HEK293 cells), 3.00 Å")),
             para(run("Human ", "CCCCCC"), run("Widget pump member 2 (WDP2"), run(" or also called WP-2", "CCCCCC"),
                  run("), "), run("in E1 state", "FF0000"),
                  run(": Homo sapiens  E  (expressed in HEK293 cells), 3.10 Å")),
             para(run("cryo-EM structure")),
             para(run("with bound X", "FF0000"), run(", 3.52 Å: 9ZZB")),
             para(run("state 2, 3.71 Å: 9ZZC")),
             para(run("an old line, 4.00 Å: 9ZZD", strike=True))),
        cell(para(run("Family: Alpha-Helical")), para(run("Subfamily: "), run("Widget pumps", "CCCCCC"),
                                                       run("P-type ATPase", "990000")),
             para(run("Not unique, family master: 9ZZ0")), para(run("PubMed ID:")), para(run("12345678")),
             para(run("Sort after 9ZY1")), para(run("Ready for upload", "FF0000"))),
    ]
    merged_top = [cell(para(run("13")), para(run("Bo")), merge="restart"), cell(para(run("9ZZE"))),
                  cell(para(run("Gadget channel")), para(run(": Escherichia coli  B , 2.50 Å")),
                       para(run("x-ray structure"))),
                  cell(para(run("Family: Beta Barrel Subfamily: Porins")), para(run("Unique family master")))]
    merged_low = [cell(merge="continue"), cell(para(run("9ZZF"))),
                  cell(para(run("Thing transporter K"), run("+", va="superscript"),
                            run(", apo form: Bos taurus  E , 3.2 Å")), para(run("cryo-EM structure"))),
                  cell(para(run("Ok for upload")))]
    return [HEADER_ROW, corrected, merged_top, merged_low]


def test_colour_kinds():
    assert t.colour_kind("FF0000") == "red" and t.colour_kind("990000") == "red" and t.colour_kind("980000") == "red"
    assert t.colour_kind("CCCCCC") == "gray" and t.colour_kind("d9d9d9") == "gray"
    assert t.colour_kind("C82613") == "red"            # dark red
    assert t.colour_kind("999999") == "gray"           # mid gray
    for c in ("000000", "222222", "333333", "262626", "505050", None, "auto", "0000FF", "52C3C3", "FFFFFF"):
        assert t.colour_kind(c) == "normal", c
    assert t.colour_kind("000000", strike=True) == "gray"


def test_parse_rows_final_original_and_edits():
    rows = t.parse_rows(make_docx(example_rows()))
    r = rows[0]
    assert (r["no"], r["curator"], r["date"], r["mainPdb"]) == (12, "Ann", "1/2/26", "9ZZA")
    e = r["entry"]
    assert r["masterLine"].startswith("9ZZ0:")
    assert e["name"] == "Widget pump member 2 (WDP2), in E1 state"
    assert (e["species"], e["domain"], e["host"], e["resolution"]) == ("Homo sapiens", "E", "HEK293 cells", "3.10")
    assert e["method"] == "cryo-EM structure"
    assert [(x["what"], x["res"], x["pdb"]) for x in e["related"]] == [("with bound X", "3.52", "9ZZB"),
                                                                     ("state 2", "3.71", "9ZZC")]
    # the original (before correction): gray text back, red text gone
    o = r["original"]["entry"]
    assert o["name"] == "Human Widget pump member 2 (WDP2 or also called WP-2)"
    assert [x["pdb"] for x in o["related"]] == ["9ZZB", "9ZZC", "9ZZD"]
    assert o["related"][0]["what"] == ""
    assert r["subfamily"] == "P-type ATPase" and r["original"]["subfamily"] == "Widget pumps"
    assert (r["family"], r["master"], r["pubmed"], r["sort"]) == ("Alpha-helical transmembrane", "9ZZ0", "12345678",
                                                                  {"rel": "after", "pdb": "9ZY1"})
    assert r["reviewed"] and r["status"]["red"] and r["clean"]
    kinds = {(x["old"].strip(), x["new"].strip(), x["type"]) for x in r["edits"]}
    assert ("Human", "", "delete") in kinds and ("", "in E1 state", "insert") in kinds
    assert ("Widget pumps", "P-type ATPase", "replace") in kinds


def test_split_lines_merged_cells_and_markup():
    rows = t.parse_rows(make_docx(example_rows()))
    top, low = rows[1], rows[2]
    assert top["entry"]["name"] == "Gadget channel" and top["entry"]["species"] == "Escherichia coli"
    assert (top["entry"]["domain"], top["entry"]["resolution"]) == ("B", "2.50")  # joined across paragraphs
    assert top["family"] == "Beta-barrel transmembrane" and top["subfamily"] == "Porins" and top["master"] == "unique"
    assert not top["reviewed"]
    # a vertically merged first column inherits the row number and curator
    assert low["no"] == 13 and low["curator"] == "Bo" and low["col0Merged"]
    assert low["entry"]["name"] == "Thing transporter K<sup>+</sup>, apo form"
    assert low["reviewed"] and low["status"]["kind"] == "ok"


def test_split_header_variants():
    h = t.split_header("Widget pump (WDP1), with bound Y: Homo sapiens  E  (expressed in Spodoptera frugiperda), 2.95 Å")
    assert (h["name"], h["species"], h["domain"], h["host"], h["resolution"]) == \
        ("Widget pump (WDP1), with bound Y", "Homo sapiens", "E", "Spodoptera frugiperda", "2.95")
    h = t.split_header("Gizmo complex, apo form, Mus musculus (expressed in E. coli), 2.29 Å")
    assert (h["name"], h["species"], h["sep"]) == ("Gizmo complex, apo form", "Mus musculus", "comma")
    h = t.split_header("Gizmo: Bos taurus E , 3.0 Å (x-ray data)")
    assert (h["domain"], h["resolution"], h["resNote"]) == ("E", "3.0", "x-ray data")
    assert t.split_header("with bound Y, 3.10 Å: 9ZZB") is None or t.related_line("with bound Y, 3.10 Å: 9ZZB")
    assert t.split_header("cryo-EM structure") is None


def test_related_line_variants():
    assert t.related_line("with bound Y, 3.10 Å: 9ZZB")["what"] == "with bound Y"
    r = t.related_line("apo, inactive form: 3.28 Å, 9ZZC")
    assert (r["what"], r["res"], r["pdb"]) == ("apo, inactive form", "3.28", "9ZZC")
    r = t.related_line("local refinement 2.90 Å:9ZZD (x-ray diffraction)")
    assert (r["what"], r["pdb"], r["note"]) == ("local refinement", "9ZZD", "(x-ray diffraction)")
    r = t.related_line("state 4, 3.03 Å: 9ZZEOCT")
    assert r["pdb"] == "9ZZE"
    assert t.related_line("PubMed ID: 12345678") is None


def test_meta_labels_on_one_line_and_master_forms():
    m = t.parse_meta(["Family: Alpha Helical Subfamily: GPCR Class A", "Family master:9ZZ1 PubMed ID:12345678"])
    assert (m["subfamily"], m["master"], m["pubmed"]) == ("GPCR Class A", "9ZZ1", "12345678")
    m = t.parse_meta(["Family: ALPHA-HELICAL", "Subfamily: Channels", "Not a unique family: 9ZZ2"])
    assert m["master"] == "9ZZ2"
    m = t.parse_meta(["Alpha-Helical", "Subfamily:", "P-type ATPase", "unique, no family master", "Pubmed ID: "])
    assert (m["family"], m["subfamily"], m["master"]) == ("Alpha-helical transmembrane", "P-type ATPase", "unique")
    m = t.parse_meta(["Family: Beta-Barrel", "Parent: 9ZZ3"])
    assert m["master"] == "9ZZ3"


def test_status_forms():
    for s in ("Ready for upload", "ready to upload", "Ready for a upload", "Read to upload", "Ok for upload"):
        assert t.find_status([[s]], [[[("normal", s)]]])["ready"], s
    assert not t.find_status([["Not ready to upload"]], [[[("normal", "Not ready to upload")]]])["ready"]
    assert not t.find_status([["Already uploaded"]], [[[("normal", "Already uploaded")]]])["ready"]
    # struck-out status does not count
    st = t.find_status([[""]], [[[("gray", "Ready to upload")]]])
    assert not st["ready"] and st["struckOut"]


def test_split_keeps_row_families_together():
    def row(i, pdb, master, name, sub="S"):
        return {"index": i, "mainPdb": pdb, "master": master, "subfamily": sub, "pubmed": None, "reviewed": True,
                "text": {}, "entry": {"name": name, "related": []}, "clean": True}
    rows = [row(i, f"9Z{i:02d}", "9ZZ0" if i % 3 == 0 else "unique", f"Protein {i // 2}") for i in range(1, 40)]
    s1, s2 = t.split_rows(rows), t.split_rows(rows)
    assert s1 == s2 and set(s1.values()) == {"train", "heldout"}
    fam = {s1[r["index"]] for r in rows if r["master"] == "9ZZ0"}
    assert len(fam) == 1
    for r in rows:  # rows of the same protein name and subfamily go together
        same = [x for x in rows if t.protein_key(x["entry"]["name"]) == t.protein_key(r["entry"]["name"])]
        assert len({s1[x["index"]] for x in same}) == 1


def test_eval_helpers():
    assert te.norm("Ca<sub>v</sub>2.1 channel, ") == "Cav2.1 channel"
    assert te.f1("with bound X", "with bound X") == 1.0 and 0 < te.f1("with bound X", "bound Y") < 1
    names = {"G01-S001": "G Protein-Coupled Receptors: Class A", "G01-S002": "G Protein-Coupled Receptors: Class B1",
             "G01-S003": "Solute Carrier (SLC) Transporter Superfamily", "G01-S004": "P-type ATPase"}
    assert te.match_subgroup("GPCR Class A", names) == {"G01-S001"}
    assert te.match_subgroup("GPCR classA", names) == {"G01-S001"}
    assert te.match_subgroup("SLC", names) == {"G01-S003"}
    assert te.match_subgroup("Widget things", names) == set()


def test_same_organism():
    assert te.organism("S. frugiperda") == te.organism("Spodoptera frugiperda")
    assert te.organism("HEK293 cells") == te.organism("Homo sapiens")
    assert te.organism("Escherichia coli K-12") == te.organism("E. coli")
    assert te.organism("Mus musculus") != te.organism("Homo sapiens")


def test_removed_gray_keeps_a_word_separator():
    segs = [("normal", "Not unique, family master"), ("gray", ".. "), ("red", "9ZZ0")]
    assert t._texts(segs)[0] == "Not unique, family master 9ZZ0"
    assert t.parse_meta([t._texts(segs)[0]])["master"] == "9ZZ0"
    assert t._texts([("normal", "with bound"), ("gray", " "), ("normal", "widgetin, 2.80 Å: 9ZZB")])[0] == \
        "with bound widgetin, 2.80 Å: 9ZZB"
    assert t._texts([("normal", "state"), ("gray", " 1"), ("red", "2")])[0] == "state 2"
    # no space or punctuation at the gray text's ends: the neighbours join as written
    assert t._texts([("normal", "Class B"), ("gray", "1"), ("red", "2")])[0] == "Class B2"
    # the original text (red removed) keeps its separators the same way
    assert t._texts([("normal", "pump"), ("red", " in E1 state"), ("normal", "s")])[1] == "pump s"


def test_style_colours_and_auto():
    styles = ('<w:style w:type="paragraph" w:styleId="Red"><w:rPr><w:color w:val="FF0000"/></w:rPr></w:style>'
              '<w:style w:type="character" w:styleId="Gone"><w:rPr><w:color w:val="CCCCCC"/></w:rPr></w:style>')
    red_para = ('<w:p><w:pPr><w:pStyle w:val="Red"/></w:pPr>' + run("fixed ") +
                '<w:r><w:rPr><w:color w:val="auto"/></w:rPr><w:t xml:space="preserve">plain</w:t></w:r></w:p>')
    gone = ('<w:p><w:r><w:rPr><w:rStyle w:val="Gone"/></w:rPr><w:t xml:space="preserve">old </w:t></w:r>' +
            run("new", "C82613") + run(" x", "999999") + "</w:p>")
    rows = t.read_table(make_docx([[cell(red_para), cell(gone)]], styles=styles))
    assert rows[0]["cells"][0][0] == [("red", "fixed "), ("normal", "plain")]
    assert rows[0]["cells"][1][0] == [("gray", "old "), ("red", "new"), ("gray", " x")]


def test_supervisor_decisions_outside_labels():
    assert t.decisions("let's make 9ZZA as a unique protein.", "9ZZA") == "unique"
    assert t.decisions("make it a unique protein", "9ZZA") == "unique"
    assert t.decisions("make 9ZZQ a unique protein", "9ZZA") is None        # about another structure
    assert t.decisions("Not unique, family master: 9ZZ0", "9ZZA") == "9ZZ0"
    assert t.decisions("Please upload it right after 9ZZ1 (family master: 9ZZ0)", "9ZZA") is None
    comments = ('<w:comment w:id="3" w:author="Someone"><w:p>' + run("we need to list 9ZZE and 9ZY9 as unique "
                "proteins.") + "</w:p></w:comment>")
    rows = [HEADER_ROW,
            [cell(para(run("1"))), cell(para(run("9ZZA"))),
             cell(para(run("Widget pump: Homo sapiens  E , 3.10 Å")), para(run("cryo-EM structure"))),
             cell(para(run("Family master: 9ZZ0 ("), run("let's make 9ZZA as a unique protein.)", "FF0000")),
                  para(run("Ready for upload")))],
            [cell(para(run("2"))), cell(para(run("9ZZE"))),
             cell(para('<w:commentRangeStart w:id="3"/>' + run("Gadget: Bos taurus  E , 2.10 Å")),
                  para(run("cryo-EM structure"))),
             cell(para(run("Not unique, family master: 9ZZ0")), para(run("Ready for upload")))]]
    a, b = t.parse_rows(make_docx(rows, comments=comments))
    assert a["master"] == "unique" and a["masterLabelled"] == "9ZZ0" and a["masterOverride"] == "red"
    assert b["master"] == "unique" and b["masterOverride"] == "comment"
    assert b["wordComments"][0]["text"].startswith("we need to list")


def test_entry_asides_split_related_and_main_pdb():
    e = t.parse_entry(["Widget pump: Homo sapiens  E , 3.10 Å", "cryo-EM structure",
                       "with bound X", ", 3.56 Å: 9ZZB",
                       "//in a bigger complex, 1.80 Å: 9ZY1", "another note, 2.00 Å: 9ZY2//",
                       "apo form, 3.20 Å: 9ZZC",
                       "3.30 Å: 9ZZA",
                       "In mpstruc-",
                       "9ZY1: Widget complex: Homo sapiens  E , 1.80 Å", "with bound Y, 2.29 Å: 9ZY3"], "9ZZA")
    main = e["entries"][0]
    assert [(r["what"], r["pdb"]) for r in main["related"]] == [("with bound X", "9ZZB"), ("apo form", "9ZZC")]
    assert len(e["entries"]) == 1
    e = t.parse_entry(["Widget pump: Homo sapiens  E , 3.10 Å", "cryo-EM structure", "apo form, 3.20 Å: 9ZZC",
                       "9ZY1: Widget complex: Homo sapiens  E , 1.80 Å", "cryo-EM structure",
                       "with bound Y, 2.29 Å: 9ZY3"], "9ZZA")
    assert [r["pdb"] for r in e["entries"][0]["related"]] == ["9ZZC"]
    assert e["entries"][1]["pdb"] == "9ZY1" and [r["pdb"] for r in e["entries"][1]["related"]] == ["9ZY3"]


def test_split_joins_official_masters_and_uniprot():
    def row(i, pdb, name, sub):
        return {"index": i, "mainPdb": pdb, "master": "unique", "subfamily": sub, "pubmed": None, "reviewed": True,
                "text": {}, "entry": {"name": name, "related": []}, "clean": True}
    rows = [row(i, f"9Z{i:02d}", f"Protein {i}", f"S{i}") for i in range(1, 41)]
    official = {"9Z01": "9ZZ0", "9Z02": "9ZZ0"}                     # both listed under one official master
    ups = {"9Z03": {"P11111"}, "9Z04": {"P11111"}}                  # same protein
    ups.update({f"9Z{i:02d}": {"P99999"} for i in range(10, 20)})   # a helper in many rows: ignored
    s = t.split_rows(rows, official_master=official, uniprots=ups)
    assert s[1] == s[2] and s[3] == s[4]
    assert len({s[i] for i in range(10, 20)}) == 2
