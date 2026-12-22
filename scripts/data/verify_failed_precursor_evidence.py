"""Check (and optionally rebuild) the evidence for the literature failed-precursor candidates.

Inputs:
  database/external/literature_failed_precursors_candidates.json  (records with a `verification` block)
  docs/literature/failed_precursors/manifest.json                  (one entry per source, key = BibTeX key)
  docs/literature/failed_precursors/pdf/<key>.pdf|.xml             (local copies; gitignored)

Checks:
  * every evidence quote occurs on the cited page of the cited file (`pdftotext -raw` text,
    whitespace, case, ligatures and line-end hyphens ignored; XML: whole text, no page);
  * every bib_key used by a record exists in the manifest and in references.bib;
  * every manifest entry marked downloaded has its local file.

Usage:
    python scripts/data/verify_failed_precursor_evidence.py            # check only
    python scripts/data/verify_failed_precursor_evidence.py --build    # rewrite references.bib, EVIDENCE.md, README.md, then check
    python scripts/data/verify_failed_precursor_evidence.py --allow-missing   # skip quotes whose local file is absent
Needs poppler's `pdftotext` on PATH (or --pdftotext PATH). Exit code 1 if any check fails.
"""
import argparse
import collections
import html
import json
import os
import re
import shutil
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
CAND = os.path.join(ROOT, "database", "external", "literature_failed_precursors_candidates.json")
FOLD = os.path.join(ROOT, "docs", "literature", "failed_precursors")
MANIFEST = os.path.join(FOLD, "manifest.json")
BIB = os.path.join(FOLD, "references.bib")
EVIDENCE = os.path.join(FOLD, "EVIDENCE.md")

SUB = {"ﬁ": "fi", "ﬂ": "fl", "ﬀ": "ff", "ﬃ": "ffi", "ﬄ": "ffl", "◦": "°", "∘": "°",
       "−": "-", "–": "-", "—": "-", "‐": "-", "‑": "-", "‘": "'", "’": "'",
       "“": '"', "”": '"', " ": " ", "′": "'"}
LABELS = ["negative", "conditional", "not_failure", "insufficient", "unverified"]


def norm(s, dehyphen):
    for a, b in SUB.items():
        s = s.replace(a, b)
    if dehyphen:
        s = re.sub(r"-\s*\n\s*", "", s)
    return re.sub(r"\s+", "", s).casefold()


def load_pages(path, pdftotext):
    """List of page texts (one element for XML)."""
    if path.endswith(".xml"):
        with open(path, encoding="utf-8", errors="replace") as f:
            return [html.unescape(re.sub(r"<[^>]+>", " ", f.read()))]
    out = subprocess.run([pdftotext, "-raw", "-enc", "UTF-8", path, "-"], capture_output=True, check=True)
    return out.stdout.decode("utf-8", errors="replace").split("\f")


def find_pages(pages, quote):
    q = norm(quote, False)
    hits = [i + 1 for i, p in enumerate(pages) if q in norm(p, False) or q in norm(p, True)]
    if not hits:  # quote running over a page break counts for the first page
        hits = [i + 1 for i in range(len(pages) - 1)
                if q in norm(pages[i] + "\n" + pages[i + 1], True) or q in norm(pages[i] + "\n" + pages[i + 1], False)]
    return hits


def bib_entry(m):
    esc = lambda s: (s or "").replace("&", r"\&")
    f = [("author", esc(m.get("authors")))]
    f.append(("title", "{%s}" % esc(m["title"])))
    st = m.get("source_type")
    if st == "Patent":
        kind = "misc"
        f += [("howpublished", "Patent %s" % m["patent_number"]), ("year", m["year"]),
              ("note", "Assignee: %s" % esc(m.get("assignee")))]
    elif st == "phdthesis":
        kind = "phdthesis"
        f += [("school", "Wayne State University"), ("year", m["year"]), ("note", esc(m.get("journal")))]
    elif st in ("poster", "Preprint"):
        kind = "misc"
        f += [("howpublished", esc(m.get("journal") or "ChemRxiv preprint")), ("year", m["year"])]
    else:
        kind = "article"
        f += [("journal", esc(m.get("journal"))), ("year", m["year"]), ("volume", m.get("volume")), ("pages", m.get("pages"))]
    if m.get("doi"):
        f += [("doi", m["doi"]), ("url", "https://doi.org/" + m["doi"])]
    elif m.get("download_url"):
        f.append(("url", m["download_url"]))
    if m["pdf_status"].get("downloaded"):
        f.append(("file", os.path.relpath(os.path.join(ROOT, m["pdf_status"]["file_path"]), FOLD).replace(os.sep, "/")))
    body = ",\n".join("  %-9s = {%s}" % (k, v) for k, v in f if v not in (None, ""))
    return "@%s{%s,\n%s\n}\n" % (kind, m["id"], body)


def write_bib(manifest):
    head = ("% Sources of database/external/literature_failed_precursors_candidates.json (second pass 2026-12-19, third pass 2026-12-22).\n"
            "% Generated from manifest.json by scripts/data/verify_failed_precursor_evidence.py --build; edit the manifest, not this file.\n"
            "% Journal metadata verified against CrossRef; patents against their front page. `file` = local copy (gitignored).\n\n")
    with open(BIB, "w", encoding="utf-8") as f:
        f.write(head + "\n".join(bib_entry(m) for m in manifest))


def md_escape(s):
    return (s or "").replace("|", "\\|")


def write_evidence(records, manifest):
    man = {m["id"]: m for m in manifest}
    cnt = collections.Counter(r["verification"]["label_verified"] for r in records)
    trans = collections.Counter((r["label_suggestion"], r["verification"]["label_verified"]) for r in records)
    L = []
    w = L.append
    w("# Evidence for the literature failed-precursor candidates (second pass 2026-12-19, third pass 2026-12-22)\n")
    w("For each record of `database/external/literature_failed_precursors_candidates.json`: the first-pass label, the verified label, "
      "why, and short verbatim quotes with the page, so each judgement can be checked in the paper.\n")
    w("Generated from the JSON `verification` blocks and `manifest.json` by `scripts/data/verify_failed_precursor_evidence.py --build`; "
      "the same script checks that every quote occurs on the cited page. Edit the JSON, not this file.\n")
    w("## How to check a quote\n")
    w("1. Open `pdf/<bib key>.pdf` (local copy, gitignored; `manifest.json` gives the download URL and `references.bib` the full reference).")
    w("2. Go to the page given (the PDF page index, 1 = first page of the file, not the journal page number).")
    w("3. Ctrl+F a few words of the quote. PDF text layers can drop subscript digits, ligatures (fi, fl, ft) and degree signs, so search a shorter part if the full quote is not found.")
    w("4. Two MDPI PDFs, `vikulova2024AgPrecursors` and `karakovskaya2021IrPtMOCVD`, contain a hidden second text layer from the review draft; "
      "Ctrl+F can land on the hidden copy. Use the open-access HTML (PMC / MDPI) if the highlight looks wrong.\n")
    w("## Labels\n")
    w("| verified label | meaning |")
    w("| :--- | :--- |")
    w("| negative | the source reports a failure or unsuitability, and no use was found |")
    w("| conditional | fails under one condition (temperature, co-reactant, storage, pressure) and is used under another: in the source, in another paper listed in `sources`, or as a positive in the project DB |")
    w("| not_failure | the source reports the compound as working or promising: remove it from a negative set |")
    w("| insufficient | only a relative weakness, an expectation, or a generic class statement: not enough for a failure label |")
    w("| unverified | there is no local copy of the deciding source, or the claim is not in the text that could be read; the note gives a provisional reading where there is one |")
    w("")
    w("Confidence: **high** = the paper's own measurement with an explicit verdict; **medium** = a review or introduction statement, or own data without an explicit verdict; "
      "**low** = an expectation, an ambiguous sentence, or a patent background assertion.\n")
    w("The third pass re-read every quote in its context and searched other papers for a use of the negative compounds. Papers read only as an abstract or online are "
      "paraphrased under Why and Note; they have no quote, so the script does not check them.\n")
    w("## Summary\n")
    w("| verified label | records |")
    w("| :--- | ---: |")
    for k in LABELS:
        w("| %s | %d |" % (k, cnt.get(k, 0)))
    w("| total | %d |" % len(records))
    w("")
    w("| first pass -> verified | records |")
    w("| :--- | ---: |")
    for (a, b), n in sorted(trans.items(), key=lambda x: (-x[1], x[0])):
        w("| %s -> %s | %d |" % (a, b, n))
    w("")
    changed = [r for r in records if r["label_suggestion"] != r["verification"]["label_verified"]]
    w("### Records whose label changed (%d)\n" % len(changed))
    w("| id | compound | first pass | verified | confidence |")
    w("| :--- | :--- | :--- | :--- | :--- |")
    for r in changed:
        v = r["verification"]
        w("| [%s](#%s) | %s | %s | **%s** | %s |" % (r["id"], r["id"].lower(), md_escape(r["name"]), r["label_suggestion"], v["label_verified"], v["confidence"] or "-"))
    w("")
    w("## Records\n")
    for r in records:
        v = r["verification"]
        w("### %s" % r["id"])
        w("")
        w("**%s** (%s)  " % (md_escape(r["name"]), r["metal"]))
        w("First pass: %s -> verified: **%s**, confidence: %s" % (r["label_suggestion"], v["label_verified"], v["confidence"] or "-"))
        if r.get("in_project_db"):
            w("  \nIn the project DB as a positive: %s" % r["in_project_db"])
        w("")
        w("Why: %s" % v["rationale"])
        w("")
        for e in v["evidence"]:
            m = man[e["bib_key"]]
            fp = os.path.basename(m["pdf_status"]["file_path"] or "")
            page = "p. %d" % e["page"] if e["page"] else "whole text (XML)"
            w("- `%s`, %s, `pdf/%s`: \"%s\"" % (e["bib_key"], page, fp, e["quote"]))
        if v.get("notes"):
            w("")
            w("Note: %s" % v["notes"])
        w("")
    w("## Checklist by PDF\n")
    w("Open one file and check all its quotes in page order.\n")
    by = collections.defaultdict(list)
    for r in records:
        for e in r["verification"]["evidence"]:
            by[e["bib_key"]].append((e["page"] or 0, r["id"], e["quote"]))
    for k in sorted(by):
        m = man[k]
        w("**`pdf/%s`**: %s (%s)  " % (os.path.basename(m["pdf_status"]["file_path"]), md_escape(m["title"]), m["year"]))
        for page, rid, q in sorted(by[k]):
            w("- p. %s, %s: \"%s\"" % (page or "-", rid, q))
        w("")
    with open(EVIDENCE, "w", encoding="utf-8") as f:
        f.write("\n".join(L).rstrip() + "\n")


def write_readme(manifest):
    local = [m for m in manifest if m["pdf_status"]["downloaded"]]
    other = [m for m in manifest if not m["pdf_status"]["downloaded"]]
    journals = [m for m in manifest if m.get("doi")]
    first = lambda m: (m.get("authors") or "").split(",")[0]
    recs = lambda ids: ", ".join(i.replace("LITNEG-", "") for i in ids)
    L = []
    w = L.append
    w("# Literature for the failed-precursor candidates\n")
    w("> **Scope**: sources of `database/external/literature_failed_precursors_candidates.json` (104 records, second pass 2026-12-19, third pass 2026-12-22)  ")
    w("> **Metadata check**: %d / %d DOI sources verified against CrossRef; %d patents against their front page; 1 poster and 1 dissertation against the document or landing page  "
      % (sum(m["verification"]["verified"] for m in journals), len(journals), sum(m.get("source_type") == "Patent" for m in manifest)))
    w("> **Local full texts**: %d / %d in `pdf/` (gitignored, like `downloaded_papers/`)\n" % (len(local), len(manifest)))
    w("Generated from `manifest.json` by `scripts/data/verify_failed_precursor_evidence.py --build`.\n")
    w("## Files\n")
    w("| file | content |")
    w("| :--- | :--- |")
    w("| `EVIDENCE.md` | per record: first-pass label, verified label, confidence, rationale, verbatim quotes with PDF page; checklist by PDF |")
    w("| `references.bib` | BibTeX, one entry per source; the key is also the local file name |")
    w("| `manifest.json` | per source: metadata, CrossRef check, download URL, local file status (or why it is missing), records citing it (`cited_by`) and records whose evidence it holds (`evidence_for`) |")
    w("| `pdf/` | local copies, `<key>.pdf` (one `.xml`: the PMC author manuscript of Sperling 2018, which has no PDF) |")
    w("")
    w("Re-check all quotes against the PDFs (needs poppler `pdftotext`):\n")
    w("```bash")
    w("python scripts/data/verify_failed_precursor_evidence.py")
    w("```\n")
    w("## Local full texts (%d)\n" % len(local))
    w("| key (= file name) | year | first author | title | type | evidence for records |")
    w("| :--- | :---: | :--- | :--- | :--- | :--- |")
    for m in local:
        w("| `%s` | %s | %s | %s | %s | %s |" % (m["id"], m["year"], md_escape(first(m)), md_escape(m["title"]),
                                             m.get("source_type"), recs(m.get("evidence_for") or []) or "- (read, nothing used)"))
    w("")
    w("## No local copy (%d)\n" % len(other))
    w("Cited by a record without a checked quote. Not read, unless the status column says that the abstract or an online copy was read. Where a review was read instead, the record's evidence quotes the review.\n")
    w("| key | year | first author | title | status | cited by records |")
    w("| :--- | :---: | :--- | :--- | :--- | :--- |")
    for m in other:
        w("| `%s` | %s | %s | %s | %s | %s |" % (m["id"], m["year"], md_escape(first(m)), md_escape(m["title"]),
                                             md_escape(m["pdf_status"].get("reason")), recs(m["cited_by"])))
    w("")
    w("Sources named in a record without an identifiable reference (search excerpts, a vendor page, a book excerpt) have no BibTeX entry; "
      "the records that rest only on them are `unverified` in `EVIDENCE.md`.")
    with open(os.path.join(FOLD, "README.md"), "w", encoding="utf-8") as f:
        f.write("\n".join(L).rstrip() + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--build", action="store_true", help="rewrite references.bib, EVIDENCE.md and README.md before checking")
    ap.add_argument("--allow-missing", action="store_true", help="skip quotes whose local file is absent")
    ap.add_argument("--pdftotext", default=shutil.which("pdftotext"), help="path to poppler pdftotext")
    a = ap.parse_args()
    sys.stdout.reconfigure(encoding="utf-8")

    with open(CAND, encoding="utf-8") as f:
        records = json.load(f)["records"]
    with open(MANIFEST, encoding="utf-8") as f:
        manifest = json.load(f)
    man = {m["id"]: m for m in manifest}
    if a.build:
        write_bib(manifest)
        write_evidence(records, manifest)
        write_readme(manifest)
        print("wrote references.bib, EVIDENCE.md and README.md in", os.path.relpath(FOLD, ROOT))

    fails, skipped, ok = [], 0, 0
    with open(BIB, encoding="utf-8") as f:
        bib_keys = set(re.findall(r"^@\w+\{([^,]+),", f.read(), flags=re.M))
    if bib_keys != set(man):
        fails.append("references.bib and manifest.json differ: %s" % sorted(bib_keys ^ set(man)))
    for m in manifest:
        if m["pdf_status"]["downloaded"] and not os.path.exists(os.path.join(ROOT, m["pdf_status"]["file_path"])) and not a.allow_missing:
            fails.append("%s: local file missing (%s); download from %s" % (m["id"], m["pdf_status"]["file_path"], m["download_url"]))
    if not a.pdftotext:
        fails.append("pdftotext not found; pass --pdftotext")
    cache = {}
    for r in records:
        v = r.get("verification")
        if not v or v.get("label_verified") not in LABELS:
            fails.append("%s: missing or bad verification block" % r["id"])
            continue
        if v["label_verified"] != "unverified" and not v["evidence"]:
            fails.append("%s: label %s without evidence" % (r["id"], v["label_verified"]))
        for s in r["sources"]:
            if s.get("bib_key") and s["bib_key"] not in man:
                fails.append("%s: source bib_key %s not in manifest" % (r["id"], s["bib_key"]))
        for e in v["evidence"]:
            m = man.get(e["bib_key"])
            if m is None:
                fails.append("%s: evidence bib_key %s not in manifest" % (r["id"], e["bib_key"]))
                continue
            path = os.path.join(ROOT, m["pdf_status"]["file_path"] or "")
            if not os.path.isfile(path):
                if a.allow_missing:
                    skipped += 1
                    continue
                fails.append("%s: %s has no local file" % (r["id"], e["bib_key"]))
                continue
            if not a.pdftotext and not path.endswith(".xml"):
                continue
            if path not in cache:
                cache[path] = load_pages(path, a.pdftotext)
            hits = find_pages(cache[path], e["quote"])
            good = bool(hits) if e["page"] is None else e["page"] in hits
            if good:
                ok += 1
            else:
                fails.append("%s: quote not on p.%s of %s (found on %s): %s" % (r["id"], e["page"], e["bib_key"], hits or "no page", e["quote"]))
    print("quotes found on the cited page: %d; skipped (no local file): %d; failures: %d" % (ok, skipped, len(fails)))
    for x in fails:
        print("FAIL", x)
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
