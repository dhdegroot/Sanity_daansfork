"""Compare MTX inference with TSV input, including reader fallbacks and MTX files that are not sorted by gene.

Run after compiling: python3 compare_mtx.py
"""
import gzip
from pathlib import Path
import subprocess
import tempfile

import numpy as np


def main():
    binary = Path(__file__).resolve().parents[1] / "bin" / "Sanity"
    generator = np.random.default_rng(901)
    counts = generator.poisson(generator.lognormal(0, 1, (48, 32)))
    counts[0, :] = 0
    with tempfile.TemporaryDirectory(prefix="sanity-mtx-") as temporary:
        directory = Path(temporary)
        genes = directory / "genes.txt"
        cells = directory / "cells.txt"
        genes.write_text("".join(f"gene_{index}\n" for index in range(48)))
        cells.write_text("".join(f"cell_{index}\n" for index in range(32)))

        def run(matrix, destination, threads=None, temporary_folder=None):
            command = [str(binary), "-f", str(matrix), "-d", str(destination),
                       "-mtx_genes", str(genes), "-mtx_cells", str(cells),
                       "--bonsai-output-mode"]
            if threads is not None:
                command += ["-n", str(threads)]
            if temporary_folder is not None:
                command += ["-tmp", str(temporary_folder)]
            process = subprocess.run(command, capture_output=True, text=True)
            if process.returncode:
                raise RuntimeError(process.stdout + process.stderr)
            return process.stdout + process.stderr

        runs = 0
        for fractional in [False, True]:
            values = counts.astype(float) / (4 if fractional else 1)
            table = directory / "counts.tsv"
            with table.open("w") as stream:
                stream.write("\t".join(f"cell_{index}" for index in range(32)) + "\n")
                for index, row in enumerate(values):
                    stream.write(f"gene_{index}\t" + "\t".join(map(str, row)) + "\n")
            reference = directory / f"reference_{fractional}"
            run(table, reference, 1)
            entries = [f"{row + 1} {column + 1} {values[row, column]:.17g}" for row, column in zip(*np.nonzero(values))]
            # Sorted by gene, as Sanity reads it directly, and two orders for which Sanity first sorts the entries
            # into a temporary file: sorted by cell, as Cell Ranger writes its matrices, and in random order.
            orders = {"by_gene": entries,
                      "by_cell": sorted(entries, key=lambda entry: int(entry.split()[1])),
                      "shuffled": [entries[position] for position in generator.permutation(len(entries))]}
            for order, ordered_entries in orders.items():
                lines = ["%%MatrixMarket matrix coordinate real general", f"48 32 {len(entries)}"] + ordered_entries
                contents = ("\n".join(lines) + "\n").encode()
                for compressed in [False, True]:
                    matrix = directory / ("counts.mtx.gz" if compressed else "counts.mtx")
                    matrix.write_bytes(gzip.compress(contents) if compressed else contents)
                    for threads in [None, 1, 2, 12]:
                        output = directory / f"output_{fractional}_{order}_{compressed}_{threads}"
                        # The temporary file is made in the output folder, or in the folder given with -tmp.
                        scratch = directory / "scratch" if threads == 2 else None
                        if scratch is not None:
                            scratch.mkdir(exist_ok=True)
                        log = run(matrix, output, threads, scratch)
                        expected_reader = "existing" if fractional or compressed or order != "by_gene" else "fast"
                        assert f"reader={expected_reader}" in log, log
                        if expected_reader == "fast":
                            assert f"up to {threads or 4} threads" in log, log
                        assert ("MTX sorting complete" in log) == (order != "by_gene"), log
                        if order != "by_gene":
                            assert f"in {scratch if scratch is not None else output}" in log, log
                        for field in ["ltqs_measurement_approx", "ltqs_measurement_approx_error_bars",
                                      "gene_means", "gene_means_error_bars", "gene_variances",
                                      "gene_signal_to_noise"]:
                            np.testing.assert_array_equal(np.load(reference / (field + ".npy")),
                                                          np.load(output / (field + ".npy")))
                        for field in ["geneID.txt", "cellID.txt"]:
                            assert (reference / field).read_bytes() == (output / field).read_bytes()
                        # The temporary file is gone: the output folder holds the same files as for TSV input.
                        assert sorted(path.name for path in output.iterdir()) == sorted(
                            path.name for path in reference.iterdir())
                        assert scratch is None or not list(scratch.iterdir())
                        runs += 1
        # A folder for the temporary file that does not exist is reported, not created.
        process = subprocess.run([str(binary), "-f", str(matrix), "-d", str(directory / "no_scratch"),
                                  "-tmp", str(directory / "missing")], capture_output=True, text=True)
        assert process.returncode != 0 and "Cannot create a temporary file" in process.stderr, process.stderr
    print(f"PASSED: {runs} MTX runs match TSV inference exactly, including fractional/gzip fallbacks "
          "and input that is not sorted by gene")


if __name__ == "__main__":
    main()
