"""Stream this GEO's XDR data.frame RDS; retain only the seeded cell columns.

No full matrix is loaded or converted to dense. Numeric column payloads not
selected are discarded immediately. The supported serialization is deliberately
limited and rejects unexpected types rather than silently decoding them.
"""
from __future__ import annotations
import argparse
import gzip
import json
import resource
import struct
import time
from pathlib import Path
import numpy as np


class Reader:
    def __init__(self, fh):
        self.fh, self.refs = fh, []

    def raw(self, n):
        b = self.fh.read(n)
        if len(b) != n:
            raise EOFError(f"Expected {n} bytes, got {len(b)}")
        return b

    def integer(self):
        return struct.unpack(">i", self.raw(4))[0]

    def obj(self, flags=None):
        f = self.integer() if flags is None else flags
        typ = f & 255
        if typ in (254, 0):
            return None
        if typ == 255:
            index = f >> 8 or self.integer()
            return self.refs[index - 1]
        if typ == 1:
            val = self.obj()
            self.refs.append(val)
            return val
        if typ in (2, 6):
            attr = self.obj() if f & 512 else None
            tag = self.obj() if f & 1024 else None
            val, rest = self.obj(), self.obj()
            return {"tag": tag, "value": val, "next": rest, "attributes": attr}
        if typ == 9:
            n = self.integer()
            return None if n == -1 else self.raw(n).decode("utf-8" if f & (8 << 12) else "cp949")
        if typ in (13, 14, 16, 19):
            n = self.integer()
            if n < 0:
                raise ValueError("Unexpected long vector")
            if typ in (13, 14):
                arr = np.frombuffer(self.raw(n * (4 if typ == 13 else 8)), dtype=">i4" if typ == 13 else ">f8")
                val = arr.tolist()
            else:
                val = [self.obj() for _ in range(n)]
            attributes = self.obj() if f & 512 else None
            return {"value": val, "attributes": attributes} if attributes is not None else val
        raise ValueError(f"Unsupported serialization type={typ}, flags={f}, at={self.fh.tell()}")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--input", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--memory-bytes", type=int, required=True)
    args = p.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    target = out / "gse131907_seed21_allgenes_c800.npz"
    if target.exists():
        raise FileExistsError(f"Slice already exists; reuse {target}")
    t0 = time.perf_counter()
    with gzip.open(args.input, "rb") as fh:
        r = Reader(fh)
        if r.raw(2) != b"X\n":
            raise ValueError("Expected XDR R serialization")
        version, writer, minimum = r.integer(), r.integer(), r.integer()
        encoding = r.raw(r.integer()).decode() if version >= 3 else None
        flags, n_columns = r.integer(), r.integer()
        if flags & 255 != 19:
            raise ValueError("Expected root VECSXP")
        selected = np.random.default_rng(21).choice(n_columns, size=800, replace=False)
        slots = {int(col): pos for pos, col in enumerate(selected)}
        counts = None
        n_rows = None
        for col in range(n_columns):
            cflags, n = r.integer(), r.integer()
            typ = cflags & 255
            if typ not in (13, 14) or cflags & 512:
                raise ValueError(f"Unexpected column {col} flags={cflags}")
            if counts is None:
                n_rows = n
                counts = np.empty((n, 800), dtype=np.float64 if typ == 14 else np.int32)
            if n != n_rows:
                raise ValueError("Unequal column lengths")
            payload = r.raw(n * (4 if typ == 13 else 8))
            if col in slots:
                counts[:, slots[col]] = np.frombuffer(payload, dtype=">i4" if typ == 13 else ">f8")
            if col % 25000 == 0:
                print(f"streamed {col}/{n_columns} columns; retained {sum(x <= col for x in slots)}", flush=True)
        attrs = r.obj() if flags & 512 else None
        attributes = {}
        while attrs is not None:
            attributes[attrs["tag"]] = attrs["value"]
            attrs = attrs["next"]
        genes = np.asarray(attributes["row.names"], dtype=str)
        barcodes = np.asarray(attributes["names"], dtype=str)[selected]
        if genes.size != n_rows or barcodes.size != 800:
            raise ValueError("Unexpected row/column names")
        if fh.read(1):
            raise ValueError("Unexpected trailing serialized object")
    np.savez_compressed(target, counts=counts, gene_names=genes, cell_barcodes=barcodes,
                        cell_indices=selected, gene_indices=np.arange(n_rows))
    meta = dict(data_path=str(Path(args.input).resolve()), bytes=Path(args.input).stat().st_size,
                seed=21, sample_rng="numpy.random.default_rng(21).choice(replace=False)",
                sampling_once=True, source_class=attributes.get("class"), original_dim=[n_rows, n_columns],
                orientation="genes_by_cells", transposed=False, n_cells=800, n_genes=n_rows,
                serialization_version=version, source_encoding=encoding,
                read_strategy="stream XDR numeric data.frame columns; retain only 800 selected columns",
                full_matrix_materialized=False, hw_memsize=args.memory_bytes,
                extraction_wall_s=time.perf_counter()-t0,
                extraction_peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    (out / "gse131907_meta.json").write_text(json.dumps(meta, ensure_ascii=False, indent=2))
    print(json.dumps(meta, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
