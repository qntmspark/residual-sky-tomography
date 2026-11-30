"""Retrieve official public products with resumable transfers and checksums."""

import argparse
import hashlib
import json
import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
from zipfile import ZipFile


ICE = "https://icecube.wisc.edu/data-releases/20230424_Observation_of_High-Energy_Neutrinos_from_the_Galactic_Plane.zip"
DR = "https://dataverse.harvard.edu/api"
DR_META = f"{DR}/datasets/:persistentId/versions/3.0?persistentId=doi:10.7910/DVN/MMIIZA"
ZENODO = "https://zenodo.org/api/records/7070823/files"
KRA = {
    "5": "4789fc0eb36cac5d664a1b1ef281af77",
    "50": "eeed75b8ed7cfae43cbd55ec7c6ee1a1",
}
HERMES = {
    "BaseModel_All.zip": (117316504, "e3274ecd212a1f0808e9d212448fc6f5"),
    "VariableMin-Abs_H2_nside512.fits.gz": (89139152, "a70207688a562c2bf7a451cb7b16e0e9"),
    "VariableMin-Abs_HI_nside512.fits.gz": (556168677, "4bdb4f0877b776a5a0545901394016df"),
    "VariableMin-BremsH2_nside512.fits.gz": (543404702, "8903eda94a9168b5e5b438caabb06b48"),
    "VariableMin-BremsHI_nside512.fits.gz": (87869470, "6da32bd9421961821206e631994b3831"),
    "VariableMin-IC_cmb_nside512.fits.gz": (426545775, "4ffc99a541ff1758ec5e7009544c0f40"),
    "VariableMin-IC_isrf_nside512.fits.gz": (438850886, "08077725daff4969186ec1d662d93ad9"),
}
CURL = "curl.exe" if os.name == "nt" else "curl"


def digests(path):
    sha, md5 = hashlib.sha256(), hashlib.md5(usedforsecurity=False)
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            sha.update(block)
            md5.update(block)
    return {"bytes": path.stat().st_size, "sha256": sha.hexdigest(), "md5": md5.hexdigest()}


def fetch(url, path, expected=None, algorithm="sha256", size=None):
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_name(path.name + ".part")
    if not path.exists():
        # A transfer may have finished immediately before a previous interruption.
        complete = (size is not None and partial.exists() and partial.stat().st_size == size
                    and (expected is None or digests(partial)[algorithm] == expected))
        if not complete:
            command = [CURL, "-fLsS", "--retry", "3", "--connect-timeout", "20",
                       "--retry-max-time", "180", "-o", str(partial)]
            resume = ["-C", "-"] if partial.exists() and partial.stat().st_size else []
            result = subprocess.run(command + resume + [url], check=False)
            if result.returncode == 33 and resume:
                subprocess.run(command + [url], check=True)
            else:
                result.check_returncode()
        hashes = digests(partial)
        if (expected and hashes[algorithm] != expected) or (size and hashes["bytes"] != size):
            raise ValueError(f"Integrity check failed for {partial}")
        partial.replace(path)
    else:
        hashes = digests(path)
        if (expected and hashes[algorithm] != expected) or (size and hashes["bytes"] != size):
            raise ValueError(f"Integrity check failed for {path}")
    print(f"{path.name} {hashes['bytes']} {hashes['sha256']}", flush=True)
    return {"url": url, "file": path.name, **hashes}


def acquire(collection, root):
    if collection == "cascade":
        archive = root / "galactic-plane-2023.zip"
        records = [fetch(ICE, archive, "d88e51d68440c0866dcbc0c4a7af0b997694e4e6803d44f265486807ea3733d1")]
        with ZipFile(archive) as zipped:
            if zipped.testzip() is not None:
                raise ValueError("IceCube archive failed CRC validation")
            zipped.extractall(root / "icecube2023")
        return records
    if collection == "kra":
        with ThreadPoolExecutor(max_workers=2) as pool:
            jobs = []
            for energy, md5 in KRA.items():
                filename = f"KRA-gamma_{energy}PeV_maps_energies.tuple.npy"
                jobs.append(pool.submit(fetch, f"{ZENODO}/{filename}/content?download=1",
                                        root / "kra" / filename, md5, "md5", 806880982))
            return [job.result() for job in jobs]
    if collection == "hermes":
        with ThreadPoolExecutor(max_workers=4) as pool:
            jobs = [pool.submit(fetch, f"https://zenodo.org/api/records/12802088/files/{filename}/content?download=1",
                                root/"hermes"/filename, md5, "md5", size)
                    for filename, (size, md5) in HERMES.items()]
            return [job.result() for job in jobs]

    metadata = root / "dr2-v3.json"
    records = [fetch(DR_META, metadata)]
    version = json.loads(metadata.read_text(encoding="utf-8"))["data"]
    if (version["versionNumber"], version["versionMinorNumber"]) != (3, 0):
        raise ValueError("Expected IceTracks-DR2 v3.0")
    with ThreadPoolExecutor(max_workers=4) as pool:
        jobs = {}
        for item in version["files"]:
            directory = item.get("directoryLabel") or ""
            raw = item["dataFile"]
            # Dataverse ingests some CSVs into TSV. Use its official original-format option.
            original = raw.get("originalFileName")
            label = original or item["label"]
            format_query = "?format=original" if original else ""
            checksum = raw.get("checksum", {})
            expected = None if original or checksum.get("type") != "MD5" else checksum["value"]
            size = raw.get("originalFileSize") if original else raw["filesize"]
            url = f"{DR}/access/datafile/{raw['id']}{format_query}"
            path = root / "dr2" / directory / label
            jobs[pool.submit(fetch, url, path, expected, "md5", size)] = (directory, raw["id"])
        for job, (directory, file_id) in jobs.items():
            records.append({**job.result(), "directory": directory, "dataverse_file_id": file_id})
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collection", choices=["cascade", "kra", "dr2", "hermes"])
    parser.add_argument("--cache", required=True, type=Path)
    args = parser.parse_args()
    records = acquire(args.collection, args.cache)
    manifest = args.cache / f"{args.collection}-downloads.json"
    manifest.write_text(json.dumps(records, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
