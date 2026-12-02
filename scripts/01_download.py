"""Download ENA-generated FASTQ files and check exact archived MD5 values."""
import argparse
import datetime
import gzip
import time
import urllib.request
from pathlib import Path
from pig_io import read_manifest, write_tsv, md5_file

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("--manifest", default="metadata/pilot_manifest.tsv")
p.add_argument("--limit", type=int, default=0, help="0 downloads every manifest row; 1 checks the first sample only")
a = p.parse_args()
rows = read_manifest(a.manifest)
if a.limit < 0:
    p.error("--limit must be non-negative")
if a.limit:
    rows = rows[:a.limit]
audit = []
stamp = datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%SZ")
logfile = Path("logs") / f"download_audit_{stamp}.tsv"
for row in rows:
    for end in (1, 2):
        dest = Path(row[f"fastq_{end}"])
        dest.parent.mkdir(parents=True, exist_ok=True)
        expected = row[f"md5_{end}"].lower()
        expected_size = int(row[f"bytes_{end}"])
        url = row[f"url_{end}"]
        try:
            if dest.exists():
                if dest.stat().st_size != expected_size or md5_file(dest) != expected:
                    raise ValueError(f"Existing file is not the expected ENA file: {dest}. Preserve it and investigate; not overwritten.")
                status = "existing_md5_match"
            else:
                temporary = dest.with_suffix(dest.suffix + ".part")
                success = False
                for attempt in range(1, 4):
                    try:
                        request = urllib.request.Request(url, headers={"User-Agent": "pig-public-16s-starter/2.0"})
                        with urllib.request.urlopen(request, timeout=45) as response, temporary.open("wb") as f:
                            while True:
                                block = response.read(1024 * 1024)
                                if not block:
                                    break
                                f.write(block)
                        if temporary.stat().st_size != expected_size or md5_file(temporary) != expected:
                            raise ValueError("Downloaded file size or MD5 does not match ENA archive")
                        temporary.replace(dest)
                        success = True
                        break
                    except Exception as err:
                        print(f"{row['sample_id']} R{end} attempt {attempt}: {err}", flush=True)
                        if attempt == 3:
                            raise
                        time.sleep(2 * attempt)
                if not success:
                    raise RuntimeError("Download failed")
                status = "downloaded_md5_match"
            # Read through the gzip stream so CRC/truncation errors are raised.
            with gzip.open(dest, "rb") as f:
                while f.read(1024 * 1024):
                    pass
            audit.append(dict(sample_id=row["sample_id"],end=end,path=str(dest),status=status,bytes=dest.stat().st_size,md5=expected,gzip_test="pass",source=url,checked_utc=stamp))
            write_tsv(logfile,audit)
            print(f"PASS {row['sample_id']} R{end}: MD5 and gzip integrity", flush=True)
        except Exception as err:
            audit.append(dict(sample_id=row["sample_id"],end=end,path=str(dest),status="failed: "+str(err),bytes=dest.stat().st_size if dest.exists() else 0,md5="",gzip_test="not_passed",source=url,checked_utc=stamp))
            write_tsv(logfile,audit)
            raise SystemExit("Stopped. Details saved to " + str(logfile))
print("Completed files:",len(audit),"Audit:",logfile)
