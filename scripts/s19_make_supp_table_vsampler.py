"""Write Supplementary Table S1 (vSampler matched controls) as .xlsx plus a .md twin.

The content is written into this script; nothing is recomputed (no API calls).
Writes outputs/supplement/supp_table_vsampler.xlsx (one sheet per block) and supp_table_vsampler.md (diff twin).
Usage: python scripts/s19_make_supp_table_vsampler.py [output_dir]
"""
import sys
from pathlib import Path

from openpyxl import Workbook
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side

from common import OUT

TITLE = "Supplementary Table S1. Matched-control generation (vSampler)"

BLOCKS = [
    {
        "sheet": "Software and input",
        "heading": "Software and input",
        "columns": ["Item", "Value"],
        "rows": [
            ["Software", "vSampler v1.0.2 (GitHub release, 2020-07-28; jar self-reports 1.1-SNAPSHOT), "
                         "Sampler tool; Huang et al. 2021"],
            ["Jar", "VariantSampler-1.0.2.jar, sha256 "
                    "97c29ac21d172ab217c2b7147ddf0e312f71fe6beb65b43e3c03549480e7c5fb"],
            ["Runtime", "Java 8 (Eclipse Temurin JRE 8u504-b01), heap -Xms2g -Xmx8g"],
            ["Query (-Q:coordOnly)", "204 GRCh37 chr/pos positions (S3 input), observed.coordOnly.tsv, sha256 "
                                     "105e076bf9af2f65999b4da291da67d8a9aef26d6af9818cbad74edc37f729b8"],
            ["Run date", "2026-10-25"],
        ],
    },
    {
        "sheet": "Parameters",
        "heading": "Parameters",
        "columns": ["Flag", "Value", "Meaning (vSampler documentation)"],
        "rows": [
            ["-D", "EUR.gz", "Reference panel: 1000 Genomes Phase 3 EUR, GRCh37/hg19"],
            ["-SN", "300", "Controls drawn per input variant"],
            ["-MD", "D5", "MAF within ±0.05 of the input variant"],
            ["-DD", "5000", "Distance to closest 5′ TSS (GENCODE v32) within ±5,000 bp"],
            ["-GD", "5", "Gene density within ±5 genes"],
            ["-GLD", "LD5", "Gene-density locus defined by LD r² > 0.5"],
            ["-LDD", "50", "Number of variants in LD within ±50"],
            ["-LDB", "LD5", "\"In LD\" defined as r² > 0.5"],
            ["-VFS", "true", "Variant-type-specific: SNPs matched to SNPs, indels to indels"],
            ["-EI", "true", "Input variants excluded from control pools"],
            ["-S", "20261027", "Random seed"],
            ["-CC", "false (default)", "Controls drawn from the input variant's own chromosome"],
            ["-RM", "false (default)", "Coding/noncoding region not matched"],
            ["-AN", "1 (default)", "Annotation number"],
            ["-GP, -GCT/-GCD, -TS, -CT/-M", "not set",
             "No physical-window gene density, GC content, tissue eQTL or epigenomic matching"],
        ],
    },
    {
        "sheet": "Panel files",
        "heading": "Panel files",
        "columns": ["File", "Bytes", "sha256", "Note"],
        "rows": [
            ["EUR.gz", 2255930784, "9b0cce8501e458c14d5c2d3fbaf9b288fcdc8a67549cfeb0acaff5244c1fe5f0", ""],
            ["EUR.gz.vanno", 162252979, "71d1a682cf8c723ba0693c6690812dc89e326de7a214f8b341aac1c888a9282b", ""],
            ["EUR.gz.vanno.vi", 1544219, "d72fc549e20b5d69ee1b98f1f52934342085a881969ba43383017cc165ee8761", ""],
            ["EUR.maf.idx", 179590, "12d30c978ba45891a434f4013e8d5a9e83939e0e80b315640bf5926078c4fefc", ""],
            ["EUR.maf", 394737635, "1c1d7b04668511689e70e45566e262c0b0cb1217078a601e4a58f78e02de27ba",
             "Present in the panel folder; not confirmed that Sampler reads it."],
        ],
    },
    {
        "sheet": "Outputs and set counts",
        "heading": "Outputs and set counts",
        "columns": ["Item", "Value"],
        "rows": [
            ["sampler.out.txt", "sha256 1ded609acf8181964ecba2b3c9b5e780ef94c13c3bfd91ca6b03858b9acd8249 "
                                "(the same seed gave byte-identical output on a repeat run, 2026-10-10)"],
            ["Null sets", "300 sets × 204 variants (set k = control k of each input variant)"],
            ["Unique control variants", "56,172"],
            ["Variants excluded / with no controls", "0 / 0"],
            ["Variants with fewer than 300 eligible controls",
             "34 (16.7%); median pool 182; 4,731 cells filled by vSampler repeating controls"],
            ["Variants with fewer than 50 distinct controls",
             "4 (minimum 10): rs9614460, rs1791373, rs8179460, rs11178634"],
            ["Null enrichment tests",
             "9 configurations × 300 = 2,700 (2,679 unique gene lists and PANTHER calls), plus 9 observed tests"],
            ["PANTHER settings", "Overrepresentation, Fisher's exact test, FDR, PANTHER pathways, Homo sapiens "
                                 "whole-genome reference (20,580 genes), PANTHER 19.0 (2024-06-20)"],
        ],
    },
]

FONT = "Arial"
THIN = Side(style="thin", color="BFBFBF")
BORDER = Border(left=THIN, right=THIN, top=THIN, bottom=THIN)
HEADER_FILL = PatternFill("solid", fgColor="D9D9D9")
WIDTHS = {"Item": 34, "Value": 90, "Flag": 28, "Meaning (vSampler documentation)": 70,
          "File": 18, "Bytes": 16, "sha256": 70, "Note": 60}


def cell_text(value) -> str:
    return f"{value:,}" if isinstance(value, int) else str(value)


def write_xlsx(path: Path) -> None:
    wb = Workbook()
    wb.remove(wb.active)
    for block in BLOCKS:
        ws = wb.create_sheet(block["sheet"])
        ws["A1"] = TITLE
        ws["A1"].font = Font(name=FONT, bold=True, size=12)
        ws["A2"] = block["heading"]
        ws["A2"].font = Font(name=FONT, bold=True, size=11)
        header_row = 4
        for col, name in enumerate(block["columns"], start=1):
            c = ws.cell(row=header_row, column=col, value=name)
            c.font = Font(name=FONT, bold=True)
            c.fill = HEADER_FILL
            c.border = BORDER
            c.alignment = Alignment(vertical="top", wrap_text=True)
            ws.column_dimensions[c.column_letter].width = WIDTHS.get(name, 30)
        for r, row in enumerate(block["rows"], start=header_row + 1):
            for col, value in enumerate(row, start=1):
                c = ws.cell(row=r, column=col, value=value)
                c.font = Font(name=FONT)
                c.border = BORDER
                c.alignment = Alignment(vertical="top", wrap_text=True)
                if isinstance(value, int):
                    c.number_format = "#,##0"
                    c.alignment = Alignment(vertical="top", horizontal="right")
        ws.freeze_panes = ws.cell(row=header_row + 1, column=1)
    wb.save(path)


def md_escape(text: str) -> str:
    return text.replace("|", "\\|")


def write_md(path: Path) -> None:
    lines = [f"# {TITLE}", ""]
    for block in BLOCKS:
        lines += [f"## {block['heading']}", ""]
        lines.append("| " + " | ".join(block["columns"]) + " |")
        lines.append("|" + "|".join("---" for _ in block["columns"]) + "|")
        for row in block["rows"]:
            lines.append("| " + " | ".join(md_escape(cell_text(v)) for v in row) + " |")
        lines.append("")
    path.write_text("\n".join(lines), encoding="utf-8", newline="\n")


if __name__ == "__main__":
    out_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else OUT / "supplement"
    out_dir.mkdir(parents=True, exist_ok=True)
    write_xlsx(out_dir / "supp_table_vsampler.xlsx")
    write_md(out_dir / "supp_table_vsampler.md")
    print("wrote", out_dir / "supp_table_vsampler.xlsx", "and", out_dir / "supp_table_vsampler.md")
