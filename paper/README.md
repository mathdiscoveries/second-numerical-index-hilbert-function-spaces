# Programs of the paper

These are the programs of the paper, with the files they read and write. The Lean proofs are in the folder above and do not use them.

| Program | What it does | Named in | Time |
| --- | --- | --- | --- |
| `paper/compute.py` | Exact checks behind the second numerical index of Hilbert-valued spaces. | Sections 1, 9, 11 | 1 s |
| `paper/ouropen_emit.py` | Record computed values for the paper. | not named in the text | used by `compute.py` |

## How to run

Start Python programs with `python3` from the directory containing the program.
The timed programs ran in a fresh copy without their recorded output. They ended without an error and gave the recorded text files here again byte for byte.
The timed runs used Python 3.11.2.
The Python import scan found no third-party imports.

These files belong to the edition 2026-12-30-v5 of the paper.

## Checksums

`SHA256SUMS` covers the files in this folder and its subfolders except this `README.md` and `SHA256SUMS` itself. Check them here with `shasum -a 256 -c SHA256SUMS`. These files are copies that differ from the originals the paper was built with:

- `numbers.json`: the name of the file format is neutral and notes of the build are left out. SHA-256 of the original: `a28fcc2a6545fd0376dd4d045bf01453d464a680014e87e43ada95127ae1020c`; of this copy: `07776cccbe4df5e32cfbf1c65be6e66599e7d6600a1aee8874a0aae76a68443d`.
- `ouropen_emit.py`: internal names in comments and messages are neutral, and the output always goes beside the script. Also, the description explains local file access. SHA-256 of the original: `f5a947a8a647e84e2a21dee47c8337de977d36fbbb3e87255c241f7c8753f99d`; of this copy: `e46084afd6a7709245362cf87a8d4a1d521dc233348d2c63a7a5fe151cdf1d5c`.
- `compute.py`: the descriptions are those of the corrected paper; the code is the same. SHA-256 of the original: `ef97ead803fadf9231489fa7a2b3802231ff731df2ebcf1ef7a91dc57e314b11`; of this copy: `e6a5e8337450e57dad1803479f8d2b96b3f2159f9a623fc76f0b64c8e31794fc`.
