# Slice a region out of a remote bigBed using range requests.  The header, autoSql, extension header and the
# compressed data blocks are kept byte-for-byte.  The chromosome tree is reduced to the one chromosome (same id),
# zoom levels and extra indexes are dropped, and the R-tree index is rebuilt.
# Handles multi-level chromosome trees (assemblies with many scaffolds).  See README.md.
# usage: bbslice_remote.py url out.bb chrom [start end]
import struct, sys, zlib, subprocess
url, dst, chrom = sys.argv[1:4]
qs, qe = (int(sys.argv[4]), int(sys.argv[5])) if len(sys.argv) > 4 else (0, 2**32 - 1)
CH = 1 << 16; cache = {}
def rd(off, n):
    out = b''
    c0 = off // CH; c1 = (off + n - 1) // CH
    for c in range(c0, c1 + 1):
        if c not in cache:
            cache[c] = subprocess.run(['curl', '-sSfL', '-m', '120', '-r', '%d-%d' % (c * CH, (c + 1) * CH - 1), url], check=True, capture_output=True).stdout
        out += cache[c]
    s = off - c0 * CH
    return out[s:s + n]
hdr = rd(0, 64)
(magic, ver, nz, ctOff, dataOff, idxOff, fc, dfc, asOff, tsOff, ubs, ext) = struct.unpack('<IHHQQQHHQQIQ', hdr)
print('header', ver, nz, ctOff, dataOff, idxOff, fc, dfc, asOff, tsOff, ubs, ext, file=sys.stderr)
assert max(asOff, tsOff, ext) < ctOff < dataOff
m, bs, ks, vs, n = struct.unpack('<IIIIQ', rd(ctOff, 24))
def cwalk(off):
    leaf, _, cnt = struct.unpack('<BBH', rd(off, 4)); off += 4
    buf = rd(off, cnt * (ks + 8)); prev = None
    for i in range(cnt):
        key = buf[i*(ks+8):i*(ks+8)+ks].rstrip(b'\0').decode(); val = buf[i*(ks+8)+ks:(i+1)*(ks+8)]
        if leaf:
            if key == chrom: return struct.unpack('<II', val)
        else:
            if key > chrom: break
            prev = struct.unpack('<Q', val)[0]
    return cwalk(prev) if (not leaf and prev is not None) else None
cid, csize = cwalk(ctOff + 32)
leaves = []
def rwalk(off):
    leaf, _, cnt = struct.unpack('<BBH', rd(off, 4)); off += 4
    sz = 32 if leaf else 24
    buf = rd(off, cnt * sz)
    for i in range(cnt):
        it = struct.unpack('<IIIIQQ' if leaf else '<IIIIQ', buf[i*sz:(i+1)*sz])
        if (it[0], it[1]) < (cid, qe) and (it[2], it[3]) > (cid, qs):
            if leaf: leaves.append(it)
            else: rwalk(it[4])
rwalk(idxOff + 48)

out = bytearray(rd(0, ctOff))
newCt = len(out)
key = chrom.encode()
out += struct.pack('<IIIIQQ', 0x78CA8C91, 1, len(key), 8, 1, 0)
out += struct.pack('<BBH', 1, 0, 1) + key + struct.pack('<II', cid, csize)
newData = len(out)
count = 0; hits = 0; ev = []; items = []; body = bytearray(); maxraw = 0
for (c0, s0, c1, e0, o, sz) in leaves:
    blk = rd(o, sz)
    raw = zlib.decompress(blk) if ubs > 0 else blk; p = 0; maxraw = max(maxraw, len(raw))
    bs0 = None; be0 = 0
    while p < len(raw):
        c, s, e = struct.unpack('<III', raw[p:p+12]); p = raw.index(b'\0', p+12) + 1
        assert c == cid, 'block spans chromosomes'
        count += 1; ev += [(s, 1), (e, -1)]; hits += (s < qe and e > qs)
        bs0 = s if bs0 is None else bs0; be0 = max(be0, e)
    items.append((cid, bs0, cid, be0, newData + 8 + len(body), sz))
    body += blk
out += struct.pack('<Q', count) + body
newIdx = len(out)
out += struct.pack('<IIQIIIIQII', 0x2468ACE0, 256, len(items), cid, min(i[1] for i in items), cid, max(i[3] for i in items), newIdx, 1, 0)
out += struct.pack('<BBH', 1, 0, len(items))
for it in items:
    out += struct.pack('<IIIIQQ', *it)
out += struct.pack('<I', magic)
struct.pack_into('<H', out, 6, 0)           # zoomLevels
struct.pack_into('<Q', out, 8, newCt)       # chromTreeOffset
struct.pack_into('<Q', out, 16, newData)    # fullDataOffset
struct.pack_into('<Q', out, 24, newIdx)     # fullIndexOffset
out[64:min(asOff, tsOff)] = bytes(min(asOff, tsOff) - 64)   # unused zoom headers
if ext:
    esz, nidx, eoff = struct.unpack('<HHQ', out[ext:ext+12])
    print('extension: extra indexes', nidx, file=sys.stderr)
    struct.pack_into('<HQ', out, ext + 2, 0, 0)
ev.sort(); depth = 0; last = 0; valid = 0; tot = 0; sq = 0; mx = 0
for pos, dlt in ev:
    if depth > 0:
        valid += pos - last; tot += depth * (pos - last); sq += depth * depth * (pos - last); mx = max(mx, depth)
    depth += dlt; last = pos
struct.pack_into('<Qdddd', out, tsOff, valid, 1.0, float(mx), float(tot), float(sq))
open(dst, 'wb').write(out)
print(dst.split('/')[-1], 'blocks', len(items), 'features', count, 'in query', hits, 'bytes', len(out), 'ubs', ubs, 'maxraw', maxraw)
