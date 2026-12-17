"""Add a Unicode map for the legacy txexs subset in this XeLaTeX build.

Run after XeLaTeX with PyMuPDF and fontTools installed. The visible content
is unchanged. Check the embedded encoding, all page rasters and links before
replacing the generated main.pdf. Historical PDF editions are never opened.
"""
import hashlib
import io
from pathlib import Path
import tempfile

import fitz
from fontTools.cffLib import CFFFontSet


def to_unicode(name):
    for prefix, symbol in (("parenleft", "("), ("parenright", ")"),
                           ("bracketleft", "["), ("bracketright", "]"),
                           ("radical", "√"), ("summation", "∑"), ("product", "∏")):
        if name.startswith(prefix):
            return symbol
    return {"uni222B": "∫", "uni222E": "∮", "uni222B.dsp": "∫",
            "bracelefttp": "⎧", "braceleftbt": "⎩", "braceleftmid": "⎨",
            "braceex": "⎪", "barex": "∣", "hatwide": "^", "tildewide": "~"}[name]


def cmap(content):
    fonts = CFFFontSet()
    fonts.decompile(io.BytesIO(content), None)
    font = fonts[fonts.fontNames[0]]
    pairs = [f"<{code:02X}> <{ord(to_unicode(name)):04X}>"
             for code, name in enumerate(font.Encoding) if name != ".notdef"]
    assert 1 <= len(pairs) <= 100
    lines = ["/CIDInit /ProcSet findresource begin", "12 dict begin", "begincmap",
             "/CIDSystemInfo << /Registry (Adobe) /Ordering (UCS) /Supplement 0 >> def",
             "/CMapName /Txexs-UCS def", "/CMapType 2 def",
             "1 begincodespacerange", "<00> <FF>", "endcodespacerange",
             f"{len(pairs)} beginbfchar", *pairs, "endbfchar", "endcmap",
             "CMapName currentdict /CMap defineresource pop", "end", "end", ""]
    return "\n".join(lines).encode("ascii")


def snapshot(doc):
    return [(hashlib.sha256(p.get_pixmap(matrix=fitz.Matrix(1.5, 1.5)).samples).digest(),
             p.get_links()) for p in doc]


def main():
    pdf = Path(__file__).with_name("main.pdf")
    with tempfile.TemporaryDirectory(dir=pdf.parent) as folder:
        dest = Path(folder)/pdf.name
        with fitz.open(pdf) as doc:
            refs = {f[0] for page in doc for f in page.get_fonts()
                    if f[3].split("+")[-1] == "txexs" and f[1] == "cff"}
            if not refs:
                raise ValueError("Expected the txexs CFF subset")
            missing = [x for x in refs if doc.xref_get_key(x, "ToUnicode")[0] == "null"]
            if not missing:
                print("All txexs mappings present")
                return
            baseline = snapshot(doc)
            for xref in missing:
                assert doc.xref_get_key(xref, "Encoding")[0] == "null"
                stream = cmap(doc.extract_font(xref)[3])
                ref = doc.get_new_xref()
                doc.update_object(ref, "<<>>")
                doc.update_stream(ref, stream)
                doc.xref_set_key(xref, "ToUnicode", f"{ref} 0 R")
            doc.save(dest)
        with fitz.open(dest) as result:
            if snapshot(result) != baseline:
                raise ValueError("Page rendering or links changed")
            text = "".join(p.get_text() for p in result)
            if any(ord(c) < 32 and c not in "\n\r\t" for c in text) or "�" in text:
                raise ValueError("Unexpected control or replacement character")
            print(len(result), "unchanged page rasters and links. Extracted sums:", text.count("∑"))
        dest.replace(pdf)


if __name__ == "__main__":
    main()
