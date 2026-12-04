# Slice a region out of a remote bigBed / bigWig using range requests.  The header, autoSql, chromosome tree and the
# compressed data and zoom blocks are kept byte-for-byte, in the original section order.  The R-tree indexes are
# rebuilt, the total summary is recomputed and extra (name) indexes are dropped.
# Zoom levels are kept, reduced to the blocks overlapping the region.  The chromosome tree must be a single
# leaf node.  See README.md.
# usage: bbslice_zoom.py url out chrom start end
import struct, sys, zlib, subprocess
url, dst, chrom, qs, qe = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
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
isBed = magic == 0x8789F2EB
zooms = [struct.unpack('<IIQQ', rd(64 + 24 * i, 24)) for i in range(nz)]
m, bs, ks, vs, n = struct.unpack('<IIIIQ', rd(ctOff, 24))
leaf, _, cnt = struct.unpack('<BBH', rd(ctOff + 32, 4))
assert leaf, 'multi-level chrom tree'
tree = rd(ctOff, 36 + cnt * (ks + 8))
cid = None
for i in range(cnt):
    o = 36 + i * (ks + 8)
    if tree[o:o+ks].rstrip(b'\0').decode() == chrom: cid = struct.unpack('<I', tree[o+ks:o+ks+4])[0]
if cid is None: sys.exit('chroms: ' + ', '.join(tree[36+i*(ks+8):36+i*(ks+8)+ks].rstrip(b'\0').decode() for i in range(cnt)))
def select(rtOff):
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
    rwalk(rtOff + 48)
    return leaves
def inflate(b):
    return zlib.decompress(b) if ubs > 0 else b
def section(out, leaves, countSize, counter):
    """Append count + blocks + r-tree.  Returns (dataOffset, indexOffset, [raw blocks])"""
    start = len(out); out += bytes(countSize)
    items = []; raws = []
    for (c0, s0, c1, e0, o, sz) in leaves:
        blk = rd(o, sz); raws.append(inflate(blk))
        items.append((c0, s0, c1, e0, len(out), sz)); out += blk
    struct.pack_into('<Q' if countSize == 8 else '<I', out, start, counter(raws))
    idx = len(out)
    out += struct.pack('<IIQIIIIQII', 0x2468ACE0, max(256, len(items)), len(items), items[0][0], items[0][1], items[-1][2], items[-1][3], idx, 1, 0)
    out += struct.pack('<BBH', 1, 0, len(items))
    for it in items: out += struct.pack('<IIIIQQ', *it)
    return start, idx, raws

stats = [0, None, None, 0.0, 0.0]; bedIv = []
def add(nb, v):
    stats[0] += nb; stats[1] = v if stats[1] is None else min(stats[1], v); stats[2] = v if stats[2] is None else max(stats[2], v)
    stats[3] += nb * v; stats[4] += nb * v * v
def countData(raws):
    nfeat = 0
    for raw in raws:
        if isBed:
            p = 0
            while p < len(raw):
                c, s, e = struct.unpack('<III', raw[p:p+12]); p = raw.index(b'\0', p+12) + 1
                nfeat += 1; bedIv.extend([(c, s, 1), (c, e, -1)])
        else:
            c, s, e, step, span, typ, _, ic = struct.unpack('<IIIIIBBH', raw[:24]); p = 24
            for i in range(ic):
                if typ == 1: a, b, v = struct.unpack('<IIf', raw[p:p+12]); p += 12; add(b - a, v)
                elif typ == 2: a, v = struct.unpack('<If', raw[p:p+8]); p += 8; add(span, v)
                else: v, = struct.unpack('<f', raw[p:p+4]); p += 4; add(span, v)
    return nfeat if isBed else len(raws)      # bigWig: section count

first = min(ctOff, dataOff)
out = bytearray(rd(0, first))
dataLeaves = select(idxOff)
if ctOff < dataOff:
    newCt = len(out); out += tree
    newData, newIdx, raws = section(out, dataLeaves, 8, countData)
else:
    newData, newIdx, raws = section(out, dataLeaves, 8, countData)
    # original order: data, chrom tree, index.  Move the index after the tree.
    idxBytes = out[newIdx:]; del out[newIdx:]
    newCt = len(out); out += tree
    shift = len(out) - newIdx; newIdx = len(out); out += idxBytes
    struct.pack_into('<Q', out, newIdx + 32, newIdx)
print('data blocks', len(dataLeaves), 'bytes so far', len(out))
for i, (red, res, zd, zi) in enumerate(zooms):
    zl = select(zi)
    nd, ni, zr = section(out, zl, 4, lambda rs: sum(len(r) // 32 for r in rs))
    struct.pack_into('<IIQQ', out, 64 + 24 * i, red, res, nd, ni)
    print(' zoom', red, 'blocks', len(zl), 'records', sum(len(r) // 32 for r in zr), 'bytes so far', len(out))
out += struct.pack('<I', magic)
struct.pack_into('<Q', out, 8, newCt); struct.pack_into('<Q', out, 16, newData); struct.pack_into('<Q', out, 24, newIdx)
if ext:
    esz, nidx, eoff = struct.unpack('<HHQ', out[ext:ext+12])
    print('extra indexes dropped:', nidx)
    struct.pack_into('<HQ', out, ext + 2, 0, 0)
if isBed:
    bedIv.sort(); depth = 0; last = (None, 0)
    for c, pos, dlt in bedIv:
        if depth > 0 and last[0] == c: add(pos - last[1], float(depth))
        depth += dlt; last = (c, pos)
if tsOff:
    struct.pack_into('<Qdddd', out, tsOff, stats[0], stats[1], stats[2], stats[3], stats[4])
open(dst, 'wb').write(out)
print(dst.split('/')[-1], 'chrom id', cid, 'total bytes', len(out), 'count', struct.unpack('<Q', out[newData:newData+8])[0])
