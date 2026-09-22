"""Read real motif rankings for Hallmark genes in the unchanged 800-cell slice.

Preserves all database motif rows and the original genome rank/background.
The optional HTTP reader requests only needed Arrow buffers. A local complete
Feather file is also supported. Download/setup time is outside scoring timing.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import http.client
import io
import json
from pathlib import Path
import sys
from threading import Lock
import time
from urllib.parse import urlsplit

URL = ("https://resources.aertslab.org/cistarget/databases/homo_sapiens/hg38/"
       "refseq_r80/mc9nr/gene_based/"
       "hg38__refseq-r80__500bp_up_and_100bp_down_tss.mc9nr.genes_vs_motifs.rankings.feather")


class HTTPRangeReader(io.RawIOBase):
    """Seekable read-only input for Arrow, one persistent connection per worker."""

    def __init__(self, url, size, metadata_cache, cache_lock, counters):
        super().__init__()
        self.url = urlsplit(url)
        self.size = size
        self.position = 0
        self.connection = None
        self.cache = metadata_cache
        self.lock = cache_lock
        self.counters = counters

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self.position

    def seek(self, offset, whence=0):
        self.position = (offset if whence == 0 else self.position + offset
                         if whence == 1 else self.size + offset)
        return self.position

    def read(self, size=-1):
        size = min(size if size >= 0 else self.size - self.position,
                   self.size - self.position)
        if size <= 0:
            return b""
        key = (self.position, size)
        with self.lock:
            value = self.cache.get(key)
        if value is None:
            for attempt in range(4):
                try:
                    if self.connection is None:
                        self.connection = http.client.HTTPSConnection(self.url.netloc, timeout=45)
                    start = self.position
                    self.connection.request("GET", self.url.path,
                        headers={"Range": f"bytes={start}-{start+size-1}"})
                    response = self.connection.getresponse()
                    if response.status != 206:
                        raise IOError(f"Server did not honor byte range: {response.status}")
                    value = response.read()
                    if len(value) != size:
                        raise IOError(f"Short read: {len(value)} of {size}")
                    with self.lock:
                        self.counters["http_requests"] += 1
                        self.counters["downloaded_bytes"] += len(value)
                        # Footer/schema/batch metadata are common to all readers.
                        if size >= 1_000_000 or size <= 10:
                            self.cache[key] = value
                    break
                except (OSError, http.client.HTTPException):
                    if self.connection:
                        self.connection.close()
                    self.connection = None
                    if attempt == 3:
                        raise
                    time.sleep(attempt + 1)
        self.position += size
        return value

    def close(self):
        if self.connection:
            self.connection.close()
            self.connection = None
        super().close()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--database", default=URL, help="complete local Feather path or HTTPS URL")
    p.add_argument("--slice", type=Path, required=True)
    p.add_argument("--gmt", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--runtime-extra", type=Path, help="append a workspace pyarrow installation")
    p.add_argument("--workers", type=int, default=8)
    args = p.parse_args()
    if args.runtime_extra:
        sys.path.append(str(args.runtime_extra.resolve()))
    import numpy as np
    import pyarrow as pa
    args.output.mkdir(parents=True, exist_ok=True)
    started = time.perf_counter()
    counters = dict(http_requests=0, downloaded_bytes=0)
    cache, lock = {}, Lock()
    remote = args.database.startswith("https://")
    source = dict(database=args.database)
    if remote:
        url = urlsplit(args.database)
        connection = http.client.HTTPSConnection(url.netloc, timeout=45)
        connection.request("HEAD", url.path)
        response = connection.getresponse()
        if response.status != 200:
            raise IOError(f"Database metadata request failed: {response.status}")
        size = int(response.getheader("Content-Length"))
        source.update(bytes=size, last_modified=response.getheader("Last-Modified"),
                      etag=response.getheader("ETag"))
        response.read(); connection.close()

    def open_source():
        return HTTPRangeReader(args.database, size, cache, lock, counters) if remote else open(args.database, "rb")

    with open_source() as handle:
        reader = pa.ipc.open_file(handle)
        schema = reader.schema
        source["record_batches"] = reader.num_record_batches
    motif_index = schema.get_field_index("motifs")
    if motif_index < 0:
        raise ValueError("Expected the author genes_vs_motifs database, with motifs index")
    background = [name for name in schema.names if name != "motifs"]
    total_genes = len(background)
    with np.load(args.slice, allow_pickle=False) as saved:
        slice_genes = saved["gene_names"].astype(str)
        cells = saved["cell_barcodes"].astype(str)
        if len(cells) != 800 or saved["expression"].shape != (len(slice_genes), 800):
            raise ValueError("Use the original saved 800-cell slice")
        np.savez(args.output / "cell_identity.npz", cell_barcodes=cells,
                 cell_indices=saved["cell_indices"], gene_indices=saved["gene_indices"],
                 gene_names=slice_genes)
    available = set(background).intersection(slice_genes)
    signatures = []
    for line in args.gmt.read_text().splitlines():
        name, _description, *members = line.split("\t")
        present = available.intersection(members)
        if len(present) >= 2:
            signatures.append((name, present))
    union = set().union(*(members for _, members in signatures))
    genes = [g for g in slice_genes if g in union]
    if not genes:
        raise ValueError("No matched Hallmark members")
    lookup = {g: i for i, g in enumerate(genes)}
    gene_sets = [dict(name=name, indices=sorted(lookup[g] for g in members))
                 for name, members in signatures]

    # Prime the shared Arrow metadata and read the complete motif identity axis.
    with open_source() as handle:
        options = pa.ipc.IpcReadOptions(included_fields=[motif_index], use_threads=False)
        motifs = pa.ipc.open_file(handle, options=options).read_all().column(0).to_pylist()
    rankings = np.lib.format.open_memmap(args.output / "rankings.npy", mode="w+",
                                         dtype=np.int16, shape=(len(motifs), len(genes)))
    if total_genes > np.iinfo(np.int16).max:
        raise ValueError("This preparer expects the selected author int16 gene ranking database")
    print(f"Preparing {len(motifs)} motifs × {len(genes)} member genes; original background {total_genes}", flush=True)

    def read_columns(names):
        fields = sorted(schema.get_field_index(name) for name in names)
        with open_source() as handle:
            options = pa.ipc.IpcReadOptions(included_fields=fields, use_threads=False)
            table = pa.ipc.open_file(handle, options=options).read_all()
        for name in table.column_names:
            column = table.column(name).combine_chunks().to_numpy(zero_copy_only=False)
            if column.dtype.kind not in "iu" or column.min() < 0 or column.max() >= total_genes:
                raise ValueError(f"Invalid original database ranks for {name}")
            rankings[:, lookup[name]] = column
        print(f"Read {len(names)} gene columns", flush=True)

    groups = [list(group) for group in np.array_split(genes, min(args.workers, len(genes))) if len(group)]
    with ThreadPoolExecutor(max_workers=len(groups)) as pool:
        list(pool.map(read_columns, groups))
    rankings.flush()
    source.update(counters, preparation_seconds=time.perf_counter()-started,
                  reader="Arrow IPC selected fields; remote HTTP byte ranges" if remote else "Arrow IPC selected fields on complete local file")
    metadata = dict(total_genes=total_genes, gene_names=genes, motif_names=motifs,
                    gene_sets=gene_sets, source=source,
                    original_gene_count=len(slice_genes), matched_slice_gene_count=len(available),
                    cells=800, cell_seed=21, slice=str(args.slice.resolve()), gmt=str(args.gmt.resolve()),
                    cell_identity=str((args.output/"cell_identity.npz").resolve()),
                    rankings_shape=list(rankings.shape), rankings_dtype=str(rankings.dtype),
                    rank_semantics="original 0-based database ranks; no reranking after gene matching",
                    set_policy="Hallmark members intersect saved 2000-gene slice and database, at least 2 retained; unit weights on retained members",
                    interpretation="motif × gene-set enrichment kernel on the gene universe selected from the fixed 800 cells; not 800 motif rows and not expression ranks",
                    runtime=dict(python=sys.version.split()[0], numpy=np.__version__, pyarrow=pa.__version__))
    (args.output / "inputs.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print(json.dumps(dict(shape=list(rankings.shape), total_genes=total_genes,
                         gene_sets=len(gene_sets), source=source), indent=2))


if __name__ == "__main__":
    main()
