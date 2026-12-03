"""Block-average a large striped Pix4D GeoTIFF by an integer factor, keeping its georeferencing exactly.

Used for the December 2026 survey (2.43 cm pixels, ~0.9 GB per file), averaged 5 x 5 to 12.15 cm before upload:
    python shrink_pix4d.py NANT3_dsm.tif "Nant Yr Odyn (December 2026)_dsm.tif" 5 dsm
    python shrink_pix4d.py NANT3_transparent_mosaic_group1.tif "Nant Yr Odyn (December 2026)_transparent_mosaic_group1.tif" 5 ortho
DSM no-data (-10000) is ignored in the averages. Needs numpy, tifffile and imagecodecs. Low memory (F rows at a time).
"""
import sys, numpy as np, tifffile

src, dst, F, kind = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
tf = tifffile.TiffFile(src); pg = tf.pages[0]
H, W, S = pg.imagelength, pg.imagewidth, pg.samplesperpixel
tags = {t.code: t.value for t in pg.tags}
nodata = float(tags.get(42113, -10000)) if kind == "dsm" else None
Ho, Wo = -(-H // F), -(-W // F); Wp = Wo * F
out = np.empty((Ho, Wo, S), np.float32)
buf = []; orow = 0


def reduce(rows):
    global orow
    a = np.concatenate(rows, 0)
    pad = np.full((a.shape[0], Wp, S), np.nan, np.float32); pad[:, :W] = a
    if kind == "dsm": pad[pad <= nodata + 1] = np.nan
    with np.errstate(all="ignore"):
        out[orow] = np.nanmean(pad.reshape(a.shape[0], Wo, F, S), axis=(0, 2))
    orow += 1


for data, idx, shape in pg.segments():
    a = np.asarray(data, np.float32).reshape(-1, W, S)
    a = a[: max(0, min(a.shape[0], H - idx[-3]))]
    for r in range(a.shape[0]):
        buf.append(a[r:r + 1])
        if len(buf) == F:
            reduce(buf); buf = []
if buf: reduce(buf)
assert orow == Ho, (orow, Ho)
if kind == "dsm":
    res = np.where(np.isfinite(out[..., 0]), out[..., 0], nodata).astype(np.float32)
else:
    res = np.round(np.nan_to_num(out)).clip(0, 255).astype(np.uint8)
scale = list(tags[33550]); scale[0] *= F; scale[1] *= F
extra = [(33550, "d", 3, tuple(scale), True), (33922, "d", 6, tuple(tags[33922]), True),
         (34735, "H", len(tags[34735]), tuple(tags[34735]), True)]
if 34736 in tags: extra.append((34736, "d", len(tags[34736]), tuple(tags[34736]), True))
if 34737 in tags: extra.append((34737, "s", 0, tags[34737], True))
if kind == "dsm": extra.append((42113, "s", 0, str(int(nodata)), True))
kw = dict(photometric="minisblack") if kind == "dsm" else dict(photometric="rgb", extrasamples=(2,))
tifffile.imwrite(dst, res, compression="deflate", tile=(256, 256), extratags=extra, **kw)
print("wrote", dst, res.shape)
