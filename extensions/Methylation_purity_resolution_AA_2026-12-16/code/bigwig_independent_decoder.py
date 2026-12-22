"""Independent BBI v4 decoder checks pybigtools and plans checked byte prefetch.

Specification: UCSC kent bbiFile.h, bPlusTree.h, cirTree.c and bwgInternal.h.
This implementation does not import pybigtools, use zoom summaries or query
outcomes. It rejects non-little-endian files and malformed/unknown sections.
The production extraction uses pybigtools, not this validation implementation.
"""
import struct
import zlib

class IndependentBigWig:
    def __init__(self, file):
        self.file = file
        h = struct.unpack('<IHHQQQHHQQIQ', self.at(0, 64))
        if h[0] != 0x888FFC26 or h[1] != 4:
            raise ValueError('Only little-endian bigWig v4 is validated')
        self.chrom_offset, self.index_offset, self.uncompress = h[3], h[5], h[10]
        magic, block, keysize, valsize, count, reserved = struct.unpack('<IIIIQQ', self.at(self.chrom_offset,32))
        if magic != 0x78CA8C91 or valsize != 8: raise ValueError('Unexpected chromosome B+tree')
        self.chromosomes = {}
        def visit(pos):
            leaf, reserved, n = struct.unpack('<BBH', self.at(pos,4))
            pos += 4
            for i in range(n):
                key = self.at(pos,keysize).split(b'\0')[0].decode('ascii'); pos += keysize
                payload = self.at(pos,8); pos += 8
                if leaf:
                    self.chromosomes[key] = struct.unpack('<II',payload)
                else: visit(struct.unpack('<Q',payload)[0])
        visit(self.chrom_offset+32)
        if len(self.chromosomes) != count: raise ValueError('Chromosome count mismatch')
        idx = struct.unpack('<IIQIIIIQII', self.at(self.index_offset,48))
        if idx[0] != 0x2468ACE0: raise ValueError('Unexpected full-data Rtree')

    def at(self, offset, count):
        self.file.seek(offset)
        b = self.file.read(count)
        if len(b) != count: raise ValueError('Truncated indexed structure')
        return b

    def blocks_for(self, chrom, start, end):
        cid, size = self.chromosomes[chrom]
        blocks=set()
        def visit(pos):
            leaf, reserved, n = struct.unpack('<BBH',self.at(pos,4)); pos += 4
            for i in range(n):
                a,b,c,d=struct.unpack('<IIII',self.at(pos,16)); pos+=16
                off=struct.unpack('<Q',self.at(pos,8))[0];pos+=8
                length=None
                if leaf: length=struct.unpack('<Q',self.at(pos,8))[0];pos+=8
                if (c,d)>(cid,start) and (a,b)<(cid,end):
                    if leaf: blocks.add((off,length))
                    else: visit(off)
        visit(self.index_offset+48)
        return sorted(blocks)

    def records(self, chrom, start, end):
        cid, size = self.chromosomes[chrom]
        records=[]
        for off,length in self.blocks_for(chrom,start,end):
            raw=self.at(off,length)
            if self.uncompress:
                raw=zlib.decompress(raw)
                if len(raw)>self.uncompress: raise ValueError('Oversized decoded block')
            p=0
            while p<len(raw):
                c,s,e,step,span,kind,reserved,n=struct.unpack_from('<IIIIIBBH',raw,p);p+=24
                for i in range(n):
                    if kind==1:
                        a,b,v=struct.unpack_from('<IIf',raw,p);p+=12
                    elif kind==2:
                        a,v=struct.unpack_from('<If',raw,p);p+=8;b=a+span
                    elif kind==3:
                        v=struct.unpack_from('<f',raw,p)[0];p+=4;a=s+i*step;b=a+span
                    else: raise ValueError('Unknown bigWig section type')
                    if c==cid and b>start and a<end: records.append((a,b,v))
            if p!=len(raw): raise ValueError('Decoded section length mismatch')
        return sorted(records)
