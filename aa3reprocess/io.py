"""Readers for AACE exports: the results table (.TXT) and the 1-second detector trace (.CHD).

.TXT: latin-1, ';'-separated, quoted. The table starts at the row whose first field is 'Sample ID'.
Fields 0-7 are shared (0 Sample ID, 1 Peak Number, 2 Cup Number, 3 Cup Type, 7 timestamp); each channel then has
8 fields starting at 8 + 8*(channel-1): nominal (standard value), result, AD (peak height), -, peak start (s),
peak marker position (s), class, -.
.CHD: ';'-separated integers, one row per second; column `channel` holds that channel's detector signal.
"""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np

CUP_BASELINE = ("BASL", "END")


@dataclass
class Cup:
    id: str
    pk: int
    cup: int
    typ: str
    nominal: float | None
    result: float | None
    ad: float | None
    start: int
    pos: int

    @property
    def is_baseline(self) -> bool:
        return self.typ in CUP_BASELINE


def _num(s):
    s = (s or "").strip()
    if not s:
        return None
    try:
        return float(s)
    except ValueError:
        return None


def read_txt(path, channel: int = 1) -> list[Cup]:
    off = 8 + 8 * (channel - 1)
    cups, started = [], False
    with open(path, encoding="latin1") as fh:
        for line in fh:
            f = [x.strip().strip('"') for x in line.rstrip("\r\n").split(";")]
            if not f or not f[0] and not started:
                continue
            if f[0] == "Sample ID":
                started = True
                continue
            if not started or len(f) < off + 6 or not f[1].strip():
                continue
            cups.append(Cup(id=f[0], pk=int(f[1]), cup=int(f[2]), typ=f[3].strip(),
                            nominal=_num(f[off]), result=_num(f[off + 1]), ad=_num(f[off + 2]),
                            start=int(float(f[off + 4])), pos=int(float(f[off + 5]))))
    return cups


def read_chd(path, channel: int = 1) -> np.ndarray:
    rows = []
    with open(path, encoding="latin1") as fh:
        for line in fh:
            p = [x for x in line.strip().split(";") if x != ""]
            if p:
                rows.append([float(x) for x in p])
    return np.array(rows)[:, channel]
