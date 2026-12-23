"""Retrieve named members of the Figshare deposit without mirroring the archive."""
import argparse
import io
import zipfile
import subprocess
from pathlib import Path

URL = "https://ndownloader.figshare.com/files/49101151"
SIZE = 3642111270
PREFIX = "Supp_data/"
GENOMES = PREFIX + "Genome_Size_Number_estimates/"
ATP = ["K02117", "K02118", "K02123", "K02124", "K02110", "K02155", "K03661"]
COGS = ["COG1155", "COG1156", "COG1269", "COG0636"]
MEMBERS = [
    PREFIX + "Taxonomy/ArcBacEuk_names.csv",
    GENOMES + "merged_data_genomes_kos_bp.csv",
    GENOMES + "COG_test/merged_data_genomes_cogs_bp.csv",
    GENOMES + "MEAN_MAX_MIN_LOESS.R",
    GENOMES + "simulations_of_LUCA_genome.csv",
    GENOMES + "COG_test/simulations_COG_LUCA.csv",
    *(PREFIX + f"Gene_Fastas/Pure_sequences/{ko}.fasta" for ko in ATP),
    *(PREFIX + f"Gene_Fastas/COG_analysis/fasta/{cog}_duprem.fas" for cog in COGS),
]


class RangeReader(io.RawIOBase):
    def __init__(self, cache=None):
        self.position = 0
        self.cache = cache

    def seekable(self):
        return True

    def tell(self):
        return self.position

    def seek(self, offset, whence=0):
        self.position = offset + (0, self.position, SIZE)[whence]
        return self.position

    def read(self, size=-1):
        size = SIZE - self.position if size < 0 else min(size, SIZE - self.position)
        if size == 0:
            return b""
        if not 0 < size <= 40_000_000:
            raise ValueError("Unexpected ZIP range length")
        end = self.position + size - 1
        requested = f"{self.position}-{end}"
        if size == 6929572 and self.position == 3635181676 and self.cache:
            data = self.cache.read_bytes()
        else:
            data = subprocess.run(
                ["curl", "--fail", "--silent", "--show-error", "--location", "--max-time",
                 "35", "--max-filesize", str(size), "--range", requested,
                 URL + "?necropsy=" + requested], check=True, capture_output=True,
            ).stdout
        if len(data) != size:
            raise OSError("Incomplete archive range")
        self.position += size
        return data


def retrieve(target, members, cache=None):
    missing = [member for member in members if not (target / Path(member).name).exists()]
    if not missing:
        return
    with zipfile.ZipFile(RangeReader(cache)) as archive:
        for member in missing:
            path = target / Path(member).name
            if not path.exists():
                path.write_bytes(archive.read(member))
            print(path.name, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("target", type=Path)
    parser.add_argument("--sequences-and-taxonomy", action="store_true")
    parser.add_argument("--directory-cache", type=Path)
    args = parser.parse_args()
    args.target.mkdir(parents=True, exist_ok=True)
    subset = [member for member in MEMBERS if not member.startswith(GENOMES)]
    retrieve(args.target, subset if args.sequences_and_taxonomy else MEMBERS, args.directory_cache)
