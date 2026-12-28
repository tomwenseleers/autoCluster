"""Download verified PLINK 2 inputs into a private work directory.

Example: python /path/to/population_genetics/download.py --cohort hgdp
The published manifest fingerprints the files used here. If an upstream file
changes, investigate the version before comparing results with the paper.
"""

import argparse
import concurrent.futures
import csv
import shutil
import time
from pathlib import Path
from urllib.parse import urljoin, urlsplit

import requests
from bs4 import BeautifulSoup

from prepare import SOURCES, file_sha

RESOURCES = "https://www.cog-genomics.org/plink/2.0/resources"
here = Path(__file__).resolve().parent


def collect(item, root, links, offline):
    name = item["file"]
    assert name == Path(name).name
    path = root / name

    def verify(f):
        if f.stat().st_size != int(item["bytes"]) or file_sha(f) != item["sha256"]:
            raise ValueError(f"File mismatch for {name}. Check the source release.")

    if not path.is_file():
        if offline:
            raise FileNotFoundError(path)
        link = links[name]
        assert urlsplit(link).scheme == "https"
        if urlsplit(link).hostname == "www.dropbox.com":
            link = link.replace("www.dropbox.com", "dl.dropboxusercontent.com", 1)
        tmp = path.with_suffix(path.suffix + ".part")
        for attempt in range(4):
            try:
                with requests.get(link, stream=True, timeout=(20, 150)) as r:
                    r.raise_for_status()
                    with tmp.open("wb") as f:
                        for chunk in r.iter_content(2**20):
                            f.write(chunk)
                break
            except requests.RequestException:
                if attempt == 3:
                    raise
                time.sleep(2 ** (attempt + 1))
        verify(tmp)
        tmp.replace(path)
    else:
        verify(path)
    print("verified", name, flush=True)
    return 1


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--cohort", nargs="+", choices=SOURCES, default=list(SOURCES))
    p.add_argument("--offline", action="store_true", help="Only validate cached files")
    p.add_argument("--jobs", type=int, choices=[1, 2, 3], default=2)
    args = p.parse_args()
    root = Path("raw")
    root.mkdir(exist_ok=True)
    with (here / "sources.csv").open() as f:
        files = [r for r in csv.DictReader(f) if r["cohort"] in args.cohort]
    size = sum(int(x["bytes"]) for x in files if not (root / x["file"]).exists())
    links = {}
    if size and not args.offline:
        if shutil.disk_usage(root).free < size + 15 * 2**30:
            raise OSError("Choose a workspace with enough temporary storage.")
        res = requests.get(RESOURCES, timeout=60)
        res.raise_for_status()
        links = {
            a.get_text(strip=True): urljoin(RESOURCES, a["href"])
            for a in BeautifulSoup(res.content, "html.parser").select("a[href]")
        }
    with concurrent.futures.ThreadPoolExecutor(args.jobs) as ex:
        print(sum(ex.map(lambda f: collect(f, root, links, args.offline), files)), "verified files")
