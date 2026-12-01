"""Language files <-> one spreadsheet (CSV), for translators who prefer a table.

    python3 application/Playground/web/i18n_sheet.py export            # -> i18n/translations.csv
    python3 application/Playground/web/i18n_sheet.py import            # translations.csv -> i18n/*.json

The CSV has one row per text (key) and one column per language (en, fr, ja, ...). Open it in
Excel, LibreOffice or Google Sheets (UTF-8), add a column named with the language code (e.g.
"es", "pt-BR", "ar"), fill it, save as CSV (UTF-8), then run "import" and build_index.py.
Never change the "key" column. Empty cells are left out (English is shown for them).
"""
import csv, json, os, sys

here = os.path.dirname(os.path.abspath(__file__))
idir = os.path.join(here, "i18n")
sheet = os.path.join(idir, "translations.csv")


def load_all():
    langs = {}
    for f in sorted(os.listdir(idir)):
        if f.endswith(".json"):
            langs[f[:-5]] = json.load(open(os.path.join(idir, f), encoding="utf-8"))
    return langs


def export():
    langs = load_all()
    codes = ["en"] + [c for c in langs if c != "en"]
    with open(sheet, "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.writer(fh)
        w.writerow(["key"] + codes)
        for k in langs["en"]:
            w.writerow([k] + [langs[c].get(k, "") for c in codes])
    print("wrote", sheet, "with", len(langs["en"]), "rows and languages", ", ".join(codes))


def import_():
    with open(sheet, newline="", encoding="utf-8-sig") as fh:
        rows = list(csv.reader(fh))
    head = rows[0]
    if head[0] != "key":
        raise SystemExit("the first column must be 'key'")
    for col, code in enumerate(head[1:], start=1):
        code = code.strip()
        if not code or code == "en":
            continue
        d = {r[0]: r[col] for r in rows[1:] if len(r) > col and r[col].strip()}
        json.dump(d, open(os.path.join(idir, code + ".json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
        print(f"i18n/{code}.json: {len(d)} texts")


if __name__ == "__main__":
    {"export": export, "import": import_}.get(sys.argv[1] if len(sys.argv) > 1 else "", lambda: print(__doc__))()
