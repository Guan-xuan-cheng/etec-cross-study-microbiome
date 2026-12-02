"""Download one- or two-file ENA libraries with MD5 and full gzip validation."""
import argparse
import datetime
import gzip
import time
import urllib.request
from pathlib import Path
from pig_io import read_manifest, write_tsv, md5_file

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--manifest", required=True)
args = parser.parse_args()
rows = read_manifest(args.manifest)
studies = {r["study_id"] for r in rows}
if len(studies) != 1:
    raise SystemExit("Use exactly one study per download manifest.")
study = next(iter(studies))
stamp = datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%SZ")
logfile = Path("logs") / f"download_audit_{study}_{stamp}.tsv"
audit = []

for row in rows:
    for end in (1, 2):
        url = row.get(f"url_{end}", "")
        if not url:
            continue
        dest = Path(row[f"fastq_{end}"])
        dest.parent.mkdir(parents=True, exist_ok=True)
        expected = row[f"md5_{end}"].lower()
        expected_size = int(row[f"bytes_{end}"])
        try:
            if dest.exists():
                if dest.stat().st_size != expected_size or md5_file(dest) != expected:
                    raise ValueError(f"Existing file is not the expected ENA file: {dest}")
                status = "existing_md5_match"
            else:
                temporary = dest.with_suffix(dest.suffix + ".part")
                for attempt in range(1, 4):
                    try:
                        request = urllib.request.Request(url, headers={"User-Agent": "pig-public-16s-study/1.0"})
                        with urllib.request.urlopen(request, timeout=60) as response, temporary.open("wb") as handle:
                            while True:
                                block = response.read(1024 * 1024)
                                if not block:
                                    break
                                handle.write(block)
                        if temporary.stat().st_size != expected_size or md5_file(temporary) != expected:
                            raise ValueError("Downloaded file size or MD5 does not match ENA archive")
                        temporary.replace(dest)
                        status = "downloaded_md5_match"
                        break
                    except Exception as error:
                        print(f"{row['sample_id']} file {end} attempt {attempt}: {error}", flush=True)
                        if attempt == 3:
                            raise
                        time.sleep(2 * attempt)
            with gzip.open(dest, "rb") as handle:
                while handle.read(1024 * 1024):
                    pass
            audit.append({
                "sample_id": row["sample_id"], "study_id": study, "end": end,
                "path": str(dest), "status": status, "bytes": dest.stat().st_size,
                "md5": expected, "gzip_test": "pass", "source": url, "checked_utc": stamp,
            })
            write_tsv(logfile, audit)
            print(f"PASS {row['sample_id']} file {end}: MD5 and gzip integrity", flush=True)
        except Exception as error:
            audit.append({
                "sample_id": row["sample_id"], "study_id": study, "end": end,
                "path": str(dest), "status": "failed: " + str(error),
                "bytes": dest.stat().st_size if dest.exists() else 0,
                "md5": "", "gzip_test": "not_passed", "source": url, "checked_utc": stamp,
            })
            write_tsv(logfile, audit)
            raise SystemExit("Stopped. Details saved to " + str(logfile))
print("Completed files:", len(audit), "Audit:", logfile)
