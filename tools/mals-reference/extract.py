"""Write raw detector traces from one ASTRA .afe7 file as CSV, on the light scattering time grid."""
import bisect, csv, gzip, sqlite3, struct, sys, tempfile, zlib


def raw(b):
    p = b[16:]
    return zlib.decompress(p) if p[:2] == b"\x78\x9c" else p


def doubles(b):
    p = raw(b)
    return struct.unpack(f"<{len(p) // 8}d", p[: len(p) // 8 * 8])


def at(t, y, x):
    i = min(max(bisect.bisect(t, x), 1), len(t) - 1)
    return y[i - 1] + (y[i] - y[i - 1]) * (x - t[i - 1]) / (t[i] - t[i - 1])


src, out = sys.argv[1], sys.argv[2]
with tempfile.NamedTemporaryFile(suffix=".sqlite") as f:
    f.write(gzip.open(src).read())
    f.flush()
    db = sqlite3.connect(f"file:{f.name}?mode=ro", uri=True)
    ls = db.execute("select m_vIndex, m_vvValue from WMatrixData where m_nDataName = 12022").fetchall()
    ri = db.execute("select m_vIndex, m_vValue from WVectorData where m_nDataName = 12025").fetchall()
    assert len(ls) == 1 and len(ri) == 1
    time, volts = doubles(ls[0][0]), doubles(ls[0][1])
    ri_time, riu = doubles(ri[0][0]), doubles(ri[0][1])
assert len(volts) == 3 * len(time)
with open(out, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["time_min", "ls49_v", "ls90_v", "ls131_v", "ri_riu"])
    for i, t in enumerate(time):
        if ri_time[0] <= t <= ri_time[-1]:
            w.writerow([f"{t:.5f}", *(f"{v:.7g}" for v in volts[3 * i : 3 * i + 3]), f"{at(ri_time, riu, t):.6g}"])
print(out, len(time), "LS points every", round(60 * (time[100] - time[99]), 3), "s; RI every", round(60 * (ri_time[100] - ri_time[99]), 3), "s", ri_time[0], ri_time[-1])
