"""Self-contained ViaFoundry reports. Tables also work with scripts disabled."""
import base64
import csv
from html import escape
from pathlib import Path
import re

STYLE = """
*{box-sizing:border-box}body{font:15px/1.6 system-ui,sans-serif;color:#192f42;margin:0;background:#f3f6f9}
main{max-width:1270px;padding:24px 3% 50px;margin:auto}h1,h2,p{margin:.4em 0}h1{font-size:26px}
h2{font-size:19px}p{color:#42586b}.kicker{color:#007463;font-weight:700;letter-spacing:.08em}
section{background:white;margin-top:20px;padding:18px 2%;border:1px solid #d7e1e9;border-radius:10px}
.scroll{overflow:auto;margin:12px 0}table{border-collapse:separate;border-spacing:0;width:100%;white-space:nowrap;
font:14px/1.5 ui-monospace,monospace;font-variant-numeric:tabular-nums}th,td{text-align:right;padding:8px 12px;
border-bottom:1px solid #e1e9ef}th{background:#16374b;color:white;white-space:normal;line-height:1.3}td{background:white}tr:nth-child(even) td{background:#f3f7fa}
th:first-child,td:first-child{text-align:left;position:sticky;left:0}summary{cursor:pointer;color:#005d69;padding:6px}
details{border-top:1px solid #d9e2e8}img{display:block;width:100%;height:auto;max-width:890px;margin:18px auto}
nav{display:flex;flex-wrap:wrap;gap:8px;margin:12px 0}nav a{background:#e4eef6;color:#184c71;
padding:5px 13px;border-radius:6px;text-decoration:none}nav a:hover{background:#cce4f6}
@media print{body{background:white}main{padding:0}th,td{padding:4px;font-size:10px}section{break-inside:avoid}}
"""


def document(path, title, body):
    path.write_text('<!doctype html><html lang="en"><meta charset="utf-8">'
                    '<meta name="viewport" content="width=device-width,initial-scale=1">'
                    f'<title>scWPS · {escape(title)}</title><style>{STYLE}</style><main>'
                    f'<div class="kicker">scWPS &nbsp; / &nbsp; QC</div><h1>{escape(title)}</h1>'
                    f'{body}</main></html>', encoding="utf-8")


def table(rows):
    def tr(row, tag):
        return '<tr>' + ''.join(f'<{tag}>{escape(str(v))}</{tag}>' for v in row) + '</tr>'
    rows = iter(rows)
    header = tr(next(rows), 'th')
    body = ''.join(tr(row, 'td') for row in rows)
    return f'<div class="scroll"><table><thead>{header}</thead><tbody>{body}</tbody></table></div>'


def section(title, body):
    return f'<section><h2>{escape(title)}</h2>{body}</section>'


def picture(path, alt):
    b64 = base64.b64encode(path.read_bytes()).decode()
    return f'<img alt="{escape(alt)}" src="data:image/png;base64,{b64}">'


STEP_COLUMNS = {
    "sample": "PCR sample", "tag": "Step", "reads": "Count",
    "previous reads": "Previous count", "diff": "Removed",
    "Ratio by step": "% of previous step", "ratio to raw": "% of raw reads",
}
STEP_LABELS = {
    "00_raw_R2": "00 · Raw R2 reads",
    "01_barcode_UMI_attached": "01 · Barcode and UMI attached",
    "02_trimmed_passing_length": "02 · Trimmed reads passing the length filter",
    "03_STAR_input": "03 · STAR input",
    "04_STAR_uniquely_mapped": "04 · Unique STAR alignments",
    "06_rmdup_exact_UMI": "06 · After exact UMI deduplication",
    "07_rmdup_UMI_mismatch": "07 · After UMI mismatch correction",
    "08_cells_after_barcode_cutoff": "08 · Reads in cells passing the barcode cutoff",
    "final total counts": "Final · UMIs assigned to genes",
}


def step_label(tag):
    mapped = re.fullmatch(r"05_samtools_q(\d+)_mapped", tag)
    if mapped:
        return f"05 · SAMtools alignments with MAPQ ≥ {mapped[1]}"
    return STEP_LABELS.get(tag, tag)


def step_report(directory, destination):
    """Use readable step names and group thousands in HTML only."""
    def read(name):
        with (directory / name).open(encoding='utf-8', newline='') as stream:
            rows = list(csv.reader(stream, delimiter='\t'))
        fields = [i for i, key in enumerate(rows[0]) if key in ("reads", "previous reads", "diff")]
        tag = rows[0].index("tag")
        rows[0] = [STEP_COLUMNS.get(key, key) for key in rows[0]]
        for row in rows[1:]:
            row[tag] = step_label(row[tag])
            for i in fields:
                if re.fullmatch(r"-?[1-9][0-9]{3,}", row[i]):
                    row[i] = f"{int(row[i]):,}"
        return rows

    total = read("step_read_summary_total.tsv")
    per_sample = read("step_read_summary.tsv")
    groups = {}
    for row in per_sample[1:]:
        groups.setdefault(row[0], [per_sample[0]]).append(row)
    details = ''.join(f'<details><summary>{escape(name)}</summary>{table(rows)}</details>'
                      for name, rows in groups.items())
    body = section("All PCR samples", table(total)) + section(f"By PCR sample ({len(groups):,})", details)
    document(destination, "QC steps", body)


if __name__ == "__main__":
    step_report(Path("steps"), Path("qc_steps.html"))
