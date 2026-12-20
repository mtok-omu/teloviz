"""Tests for the optional tidk-ends telomere call (``--ends``)."""

from __future__ import annotations

import pandas as pd
import pytest

from teloviz._mpl import plt
from teloviz.calling import EndRecord, call_from_ends
from teloviz.cli import build_parser, main
from teloviz.color import build_scheme
from teloviz.io_windows import TelovizInputError, load_ends
from teloviz.prepare import prepare
from teloviz.render import render
from teloviz.report import write_report

ENDS_HEADER = ("id\tsequence_length\tside\tstatus\ttelomere_start\ttelomere_end\t"
               "telomere_length\toffset\tstrand\twindow_limited\n")
# chr1: capped both ends. chr2: 5' capped, 3' array 1.4 kb inside (not_terminal).
# chr10: 5' absent, 3' wrong_strand.
ENDS_ROWS = [
    "chr1\t50000\tstart\tpresent\t0\t2580\t2580\t0\tC-rich\tfalse",
    "chr1\t50000\tend\tpresent\t48000\t50000\t2000\t0\tG-rich\tfalse",
    "chr2\t40000\tstart\tpresent\t6\t5082\t5076\t6\tC-rich\tfalse",
    "chr2\t40000\tend\tnot_terminal\t37000\t38548\t1548\t1452\tG-rich\tfalse",
    "chr10\t60000\tstart\tabsent\tNA\tNA\tNA\tNA\tNA\tNA",
    "chr10\t60000\tend\twrong_strand\t59000\t60000\t1000\t0\tC-rich\tfalse",
]
WIN_HEADER = "id\twindow\tforward_repeat_number\treverse_repeat_number\ttelomeric_repeat\n"


def _ends_tsv(tmp_path, rows=ENDS_ROWS):
    p = tmp_path / "x.ends.tsv"
    p.write_text(ENDS_HEADER + "\n".join(rows) + "\n")
    return p


def _windows_tsv(tmp_path):
    rows = []
    for cid, n in (("chr1", 5), ("chr2", 4), ("chr10", 6)):
        for k in range(1, n + 1):
            rows.append(f"{cid}\t{k * 10000}\t{300 if k == 1 else 0}\t0\tTTAGGG")
    p = tmp_path / "s_telomeric_repeat_windows.tsv"
    p.write_text(WIN_HEADER + "\n".join(rows) + "\n")
    return p


def _prepared():
    rows = [(c, w, 0, 0, "T") for c, n in (("chr1", 5), ("chr2", 4), ("chr10", 6))
            for w in range(10000, n * 10000 + 1, 10000)]
    df = pd.DataFrame(rows, columns=["id", "window", "forward", "reverse", "motif"])
    return prepare(df)


def test_load_ends_parses_status_length_offset(tmp_path):
    ends = load_ends(_ends_tsv(tmp_path))
    assert ends[("chr2", "end")] == EndRecord("not_terminal", 1548, 1452)
    assert ends[("chr10", "start")] == EndRecord("absent", None, None)


def test_load_ends_rejects_windows_table(tmp_path):
    with pytest.raises(TelovizInputError):
        load_ends(_windows_tsv(tmp_path))


def test_call_from_ends_maps_status():
    ends = {
        ("chr1", "start"): EndRecord("present", 2580, 0),
        ("chr1", "end"): EndRecord("present", 2000, 0),
        ("chr2", "start"): EndRecord("present", 5076, 6),
        ("chr2", "end"): EndRecord("not_terminal", 1548, 1452),
        ("chr10", "start"): EndRecord("absent"),
        ("chr10", "end"): EndRecord("wrong_strand", 1000, 0),
    }
    by = {c.id: c for c in call_from_ends(_prepared(), ends)}
    assert by["chr1"].both
    c2 = by["chr2"]
    assert c2.five and not c2.three and c2.three_inner and not c2.both
    assert c2.status == "5' only"          # inner is never counted as capped
    c10 = by["chr10"]
    assert c10.status == "none" and not (c10.five_inner or c10.three_inner)


def test_missing_sequence_gets_no_call():
    by = {c.id: c for c in call_from_ends(_prepared(), {})}
    assert all(c.status == "none" and not c.five_inner for c in by.values())


def test_inner_end_is_drawn_hollow():
    ends = {("chr2", "start"): EndRecord("present", 5076, 6),
            ("chr2", "end"): EndRecord("not_terminal", 1548, 1452)}
    prepared = _prepared()
    calls = call_from_ends(prepared, ends)
    scheme = build_scheme("sum", bin_w=100, cap=500, log=False,
                          cmap_sum="Reds", cmap_div="RdBu_r")
    fig = render(prepared, scheme, calls=calls, call_note="x")
    try:
        ax = fig.axes[0]
        hollow = [c for c in ax.collections
                  if len(c.get_facecolor()) == 0 and len(c.get_edgecolor())]
        filled = [c for c in ax.collections[1:] if len(c.get_facecolor())]
        assert len(hollow) == 1           # chr2 3'
        assert len(filled) >= 1           # chr2 5'
    finally:
        plt.close(fig)


def test_report_ends_mode_shows_tidk_columns(tmp_path):
    calls = call_from_ends(_prepared(), load_ends(_ends_tsv(tmp_path)))
    html = write_report(tmp_path / "r.html", calls, meta={
        "command": "teloviz", "input": "in.tsv", "mode": "sum", "dist_kb": "30",
        "call_min": 100, "min_count": 0, "motif": None, "window_size": 10000,
        "ends": "x.ends.tsv"}).read_text()
    assert "5' telomere (bp)" in html and "not_terminal" in html
    assert "1,452" in html                      # offset of the inner array
    assert "inner (not at the end): 1 ends" in html
    assert "5' count" not in html


def test_cli_ends_end_to_end(tmp_path, capsys):
    prefix = tmp_path / "out"
    code = main([str(_windows_tsv(tmp_path)), "--ends", str(_ends_tsv(tmp_path)),
                 "--format", "png", "-o", str(prefix)])
    assert code == 0
    assert (tmp_path / "out.sum.png").exists()
    html = (tmp_path / "out.telomere_report.html").read_text()
    assert "both ends capped: <b>1</b>" in html


def test_cli_missing_ends_returns_2(tmp_path, capsys):
    code = main([str(_windows_tsv(tmp_path)), "--ends", str(tmp_path / "no.tsv")])
    assert code == 2 and "tidk ends table not found" in capsys.readouterr().err


def test_cli_ends_with_no_call_rejected(tmp_path, capsys):
    code = main([str(_windows_tsv(tmp_path)), "--ends", str(_ends_tsv(tmp_path)),
                 "--no-call"])
    assert code == 2


def test_default_call_min_is_100():
    assert build_parser().parse_args(["x.tsv"]).call_min == 100
