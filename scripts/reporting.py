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
border-bottom:1px solid #e1e9ef}th{background:#16374b;color:white}td{background:white}tr:nth-child(even) td{background:#f3f7fa}
th:first-child,td:first-child{text-align:left;position:sticky;left:0}summary{cursor:pointer;color:#005d69;padding:6px}
details{border-top:1px solid #d9e2e8}img{display:block;width:100%;height:auto;max-width:890px;margin:18px auto}
nav{display:flex;flex-wrap:wrap;gap:8px;margin:12px 0}nav a{background:#e4eef6;color:#184c71;
padding:5px 13px;border-radius:6px;text-decoration:none}nav a:hover{background:#cce4f6}
@media print{body{background:white}main{padding:0}th,td{padding:4px;font-size:10px}section{break-inside:avoid}}
"""


def document(path, title, body):
    path.write_text('<!doctype html><html lang="zh-CN"><meta charset="utf-8">'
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


def step_report(directory, destination):
    """Only add thousands separators to the three integer columns for display."""
    def read(name):
        with (directory / name).open(encoding='utf-8', newline='') as stream:
            rows = list(csv.reader(stream, delimiter='\t'))
        fields = [i for i, key in enumerate(rows[0]) if key in ("reads", "previous reads", "diff")]
        for row in rows[1:]:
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
    body = section("全部样本", table(total)) + section(f"分 PCR 样本 · {len(groups)}", details)
    document(destination, "QC steps", body)


if __name__ == "__main__":
    step_report(Path("steps"), Path("qc_steps.html"))
