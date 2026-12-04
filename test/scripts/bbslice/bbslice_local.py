# Slice one chromosome out of a bigBed, keeping the header, autoSql, chromosome tree and the
# compressed data blocks byte-for-byte.  Zoom levels are dropped and the R-tree index is rebuilt.
# The input is a local copy of the whole file.  See README.md.
# usage: bbslice_local.py in.bb out.bb chrom
import struct, sys, zlib
src, dst, chrom = sys.argv[1:4]
d = open(src, 'rb').read()
(magic, ver, nz, ctOff, dataOff, idxOff, fc, dfc, asOff, tsOff, ubs, ext) = struct.unpack('<IHHQQQHHQQIQ', d[:64])
m, bs, ks, vs, n = struct.unpack('<IIIIQ', d[ctOff:ctOff+24])
cid = None
off = ctOff + 32
leaf, _, cnt = struct.unpack('<BBH', d[off:off+4]); off += 4
assert leaf
for i in range(cnt):
    if d[off:off+ks].rstrip(b'\0').decode() == chrom:
        cid = struct.unpack('<I', d[off+ks:off+ks+4])[0]
    off += ks + 8
leaves = []
def rwalk(off):
    leaf, _, cnt = struct.unpack('<BBH', d[off:off+4]); off += 4
    for i in range(cnt):
        if leaf:
            leaves.append(struct.unpack('<IIIIQQ', d[off:off+32])); off += 32
        else:
            rwalk(struct.unpack('<IIIIQ', d[off:off+24])[4]); off += 24
rwalk(idxOff + 48)
sel = [l for l in leaves if l[0] == cid and l[2] == cid]

out = bytearray(d[:dataOff])
count = 0; ev = []; items = []
body = bytearray()
for (c0, s0, c1, e0, o, sz) in sel:
    blk = d[o:o+sz]
    raw = zlib.decompress(blk); p = 0; lastEnd = 0
    while p < len(raw):
        c, s, e = struct.unpack('<III', raw[p:p+12]); p = raw.index(b'\0', p+12) + 1
        count += 1; ev += [(s, 1), (e, -1)]
    items.append((c0, s0, c1, e0, dataOff + 8 + len(body), sz))
    body += blk
out += struct.pack('<Q', count) + body
newIdx = len(out)
out += struct.pack('<IIQIIIIQII', 0x2468ACE0, 256, len(items), cid, items[0][1], cid, items[-1][3], newIdx, 1, 0)
out += struct.pack('<BBH', 1, 0, len(items))
for it in items:
    out += struct.pack('<IIIIQQ', *it)
out += struct.pack('<I', magic)
struct.pack_into('<H', out, 6, 0)           # zoomLevels
struct.pack_into('<Q', out, 24, newIdx)     # fullIndexOffset
out[64:asOff] = bytes(asOff - 64)           # zero the unused zoom headers
ev.sort(); depth = 0; last = 0; valid = 0; tot = 0; sq = 0; mx = 0
for pos, dlt in ev:
    if depth > 0:
        valid += pos - last; tot += depth * (pos - last); sq += depth * depth * (pos - last); mx = max(mx, depth)
    depth += dlt; last = pos
covered = valid
struct.pack_into('<Qdddd', out, tsOff, valid, 1.0, float(mx), float(tot), float(sq))
open(dst, 'wb').write(out)
print(count, 'features', covered, 'bases', len(out), 'bytes')
