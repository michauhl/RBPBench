#!/usr/bin/env python3

import argparse
import datetime
import gzip
import os
import re
import sys
import time

import requests


"""
Build a gene ID to GO IDs mapping table from Ensembl BioMart, in the format
used by rbpbench --goa-gene2go-file (and the bundled
rbpbench/content/ensembl_gene_id2go_ids.biomart.GRCh38.p14.tsv.gz):

# source: Ensembl BioMart, Ensembl Genes 116, hsapiens_gene_ensembl (Human genes (GRCh38.p14)), host jun2026.archive.ensembl.org
# date: 2026-04-29
# downloaded: 2026-12-23
gene_id	go_ids
ENSG00000210049	GO:0030533,GO:0006412
ENSG00000210082	GO:0003735,GO:0005840
...

"# key: value" header lines are read by rbpbench and shown in the GOA
section of the HTML report. "# date:" is the BioMart dataset build date
(i.e., the date of the GO annotations in this Ensembl release), or the
download date if the build date could not be obtained.

The BioMart query is sent with completionStamp="1", so the download ends
with a "[success]" line if complete. Incomplete downloads (BioMart can cut
off large queries) are detected and retried (--retries).

Examples:

Latest Ensembl release (human):
biomart_get_gene2go_table.py --out ensembl_gene_id2go_ids.biomart.tsv.gz

Mouse:
biomart_get_gene2go_table.py --dataset mmusculus_gene_ensembl --out mouse_gene_id2go_ids.biomart.tsv.gz

Fixed Ensembl release via archive host (reproducible):
biomart_get_gene2go_table.py --host https://jun2026.archive.ensembl.org --out ensembl116_gene_id2go_ids.tsv.gz

Build table from already downloaded BioMart TSV (columns: gene ID, GO ID):
biomart_get_gene2go_table.py --in biomart_raw.tsv --out ensembl_gene_id2go_ids.biomart.tsv.gz

"""


################################################################################

def setup_argument_parser():
    """Setup argparse parser."""
    help_description = """
    Build gene ID to GO IDs mapping table (gene_id<tab>go_id1,go_id2,...)
    from Ensembl BioMart, to be used with rbpbench --goa-gene2go-file.
    """
    p = argparse.ArgumentParser(add_help=False,
                                prog="biomart_get_gene2go_table.py",
                                description=help_description,
                                formatter_class=argparse.MetavarTypeHelpFormatter)
    p.add_argument("-h", "--help",
                   action="help",
                   help="Print help message")
    p.add_argument("--out",
                   dest="out_file",
                   type=str,
                   metavar='str',
                   required=True,
                   help="Output gene ID to GO IDs table file (gzipped if file name ends with .gz)")
    p.add_argument("--dataset",
                   dest="dataset",
                   type=str,
                   metavar='str',
                   default="hsapiens_gene_ensembl",
                   help="BioMart dataset name (default: hsapiens_gene_ensembl, mouse: mmusculus_gene_ensembl)")
    p.add_argument("--host",
                   dest="host",
                   type=str,
                   metavar='str',
                   default="https://www.ensembl.org",
                   help="Ensembl BioMart host. Use archive host (e.g. https://jun2026.archive.ensembl.org) for a fixed Ensembl release (default: https://www.ensembl.org, i.e., latest release)")
    p.add_argument("--in",
                   dest="in_file",
                   type=str,
                   metavar='str',
                   default=False,
                   help="Use already downloaded BioMart TSV file (columns: gene ID, GO ID, optional header line) instead of querying BioMart. Source/date header infos then are taken from --source and --date")
    p.add_argument("--raw-out",
                   dest="raw_out",
                   type=str,
                   metavar='str',
                   default=False,
                   help="Keep raw BioMart download in this file (default: temporary file next to --out, removed at the end)")
    p.add_argument("--source",
                   dest="source",
                   type=str,
                   metavar='str',
                   default=False,
                   help="Set \"# source:\" header line text (default: Ensembl release + dataset infos from BioMart)")
    p.add_argument("--date",
                   dest="date",
                   type=str,
                   metavar='str',
                   default=False,
                   help="Set \"# date:\" header line date (format: YYYY-MM-DD) (default: BioMart dataset build date, or download date if not available)")
    p.add_argument("--timeout",
                   dest="timeout",
                   type=int,
                   metavar='int',
                   default=3600,
                   help="BioMart query timeout in seconds (large queries can take > 10 min) (default: 3600)")
    p.add_argument("--retries",
                   dest="retries",
                   type=int,
                   metavar='int',
                   default=2,
                   help="Number of retries if BioMart download is incomplete or fails (default: 2)")
    return p


################################################################################

def get_biomart_url(host):
    """
    Return BioMart martservice URL for host.

    >>> get_biomart_url("https://www.ensembl.org/")
    'https://www.ensembl.org/biomart/martservice'
    >>> get_biomart_url("jun2026.archive.ensembl.org")
    'https://jun2026.archive.ensembl.org/biomart/martservice'

    """
    host = host.strip().rstrip("/")
    if not re.match(r"^https?://", host):
        host = "https://" + host
    return host + "/biomart/martservice"


################################################################################

def get_biomart_query_xml(dataset):
    """
    Return BioMart XML query for gene ID + GO ID pairs.

    >>> 'completionStamp="1"' in get_biomart_query_xml("hsapiens_gene_ensembl")
    True

    """
    return ('<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query>'
            '<Query virtualSchemaName="default" formatter="TSV" header="1" uniqueRows="1" completionStamp="1">'
            '<Dataset name="%s" interface="default">'
            '<Attribute name="ensembl_gene_id"/><Attribute name="go_id"/>'
            '</Dataset></Query>' %(dataset))


################################################################################

def get_biomart_meta_infos(martservice_url, dataset, timeout=120):
    """
    Get Ensembl release name and dataset infos (description, assembly,
    build date) from BioMart registry + dataset list. Returns dictionary
    (empty values if not available).

    """
    meta_dic = {"release": "", "description": "", "dataset_date": "", "host": ""}
    try:
        r = requests.get(martservice_url, params={"type": "registry"}, timeout=timeout)
        r.raise_for_status()
        for line in r.text.splitlines():
            if 'name="ENSEMBL_MART_ENSEMBL"' in line:
                m = re.search(r'displayName="([^"]+)"', line)
                if m:
                    meta_dic["release"] = m.group(1)
                m = re.search(r'host="([^"]+)"', line)
                if m:
                    meta_dic["host"] = m.group(1)
        r = requests.get(martservice_url, params={"type": "datasets", "mart": "ENSEMBL_MART_ENSEMBL"}, timeout=timeout)
        r.raise_for_status()
        for line in r.text.splitlines():
            cols = line.split("\t")
            if len(cols) > 2 and cols[1] == dataset:
                meta_dic["description"] = cols[2]
                m = re.search(r"(\d{4}-\d{2}-\d{2})", cols[-1])
                if m:
                    meta_dic["dataset_date"] = m.group(1)
    except requests.exceptions.RequestException as e:
        print("WARNING: could not get BioMart release infos (%s)" %(str(e)))
    return meta_dic


################################################################################

def download_biomart_table(martservice_url, dataset, raw_file,
                           timeout=3600, retries=2):
    """
    Download gene ID + GO ID pairs from BioMart into raw_file. Check for
    completion stamp ("[success]" last line). Return True if complete.

    """
    query = get_biomart_query_xml(dataset)
    for i in range(retries + 1):
        if i:
            print("Retrying (%i of %i) ... " %(i, retries))
            time.sleep(30)
        try:
            with requests.get(martservice_url, params={"query": query},
                              stream=True, timeout=timeout) as r:
                r.raise_for_status()
                with open(raw_file, "wb") as f:
                    for chunk in r.iter_content(chunk_size=1 << 20):
                        f.write(chunk)
        except requests.exceptions.RequestException as e:
            print("BioMart query failed: %s" %(str(e)))
            continue
        last_line = get_last_line(raw_file)
        if last_line == "[success]":
            return True
        print("BioMart download incomplete (last line: \"%s\")" %(last_line[:100]))
    return False


################################################################################

def get_last_line(in_file):
    """
    Return last non-empty line of file (stripped).

    """
    with open(in_file, "rb") as f:
        f.seek(0, os.SEEK_END)
        size = f.tell()
        f.seek(max(0, size - 4096))
        tail = f.read().decode("utf-8", errors="replace")
    lines = [l.strip() for l in tail.splitlines() if l.strip()]
    return lines[-1] if lines else ""


################################################################################

def read_biomart_gene2go(raw_file):
    """
    Read BioMart gene ID + GO ID pairs TSV, return gene ID -> GO IDs list
    dictionary (gene order + GO ID order as in file, duplicates removed),
    plus counts dictionary.

    >>> import tempfile
    >>> tmp = tempfile.NamedTemporaryFile("w", suffix=".tsv", delete=False)
    >>> _ = tmp.write("Gene stable ID\\tGO term accession\\nG1\\tGO:1\\nG1\\tGO:2\\nG2\\t\\nG1\\tGO:1\\nG3\\tGO:3\\n[success]\\n")
    >>> tmp.close()
    >>> d, c = read_biomart_gene2go(tmp.name)
    >>> d
    {'G1': ['GO:1', 'GO:2'], 'G3': ['GO:3']}
    >>> c["c_genes_no_go"], c["c_pairs"]
    (1, 3)
    >>> os.remove(tmp.name)

    """
    gid2go_dic = {}
    seen_gids = set()
    c_pairs = 0
    c_bad = 0
    f_open = gzip.open if is_gzipped(raw_file) else open
    with f_open(raw_file, "rt") as f:
        for line in f:
            line = line.rstrip("\r\n")
            if not line.strip() or line.strip() == "[success]":
                continue
            cols = line.split("\t")
            gid = cols[0].strip()
            go_id = cols[1].strip() if len(cols) > 1 else ""
            if not re.match(r"^GO:\d+$", go_id):
                if go_id and not go_id.startswith("GO term"):
                    c_bad += 1
                if gid and not gid.startswith("Gene stable"):
                    seen_gids.add(gid)
                continue
            seen_gids.add(gid)
            if gid not in gid2go_dic:
                gid2go_dic[gid] = []
            if go_id not in gid2go_dic[gid]:
                gid2go_dic[gid].append(go_id)
    for gid in gid2go_dic:
        c_pairs += len(gid2go_dic[gid])
    counts_dic = {"c_genes": len(gid2go_dic),
                  "c_genes_no_go": len(seen_gids - set(gid2go_dic)),
                  "c_pairs": c_pairs,
                  "c_bad": c_bad}
    return gid2go_dic, counts_dic


################################################################################

def is_gzipped(in_file):
    """Check if file is gzipped (magic bytes)."""
    with open(in_file, "rb") as f:
        return f.read(2) == b"\x1f\x8b"


################################################################################

def main():
    parser = setup_argument_parser()
    args = parser.parse_args()

    today = datetime.date.today().isoformat()
    if args.date:
        assert re.match(r"^\d{4}-\d{2}-\d{2}$", args.date), "--date format needs to be YYYY-MM-DD"
    out_dir = os.path.dirname(os.path.abspath(args.out_file))
    assert os.path.isdir(out_dir), "output folder %s does not exist" %(out_dir)

    meta_dic = {"release": "", "description": "", "dataset_date": "", "host": ""}
    remove_raw = False

    if args.in_file:
        assert os.path.isfile(args.in_file), "--in file %s does not exist" %(args.in_file)
        raw_file = args.in_file
    else:
        martservice_url = get_biomart_url(args.host)
        print("Get BioMart release infos from %s ... " %(martservice_url))
        meta_dic = get_biomart_meta_infos(martservice_url, args.dataset)
        if meta_dic["release"]:
            print("Release:  %s" %(meta_dic["release"]))
        if meta_dic["description"]:
            print("Dataset:  %s (%s)" %(args.dataset, meta_dic["description"]))
        if meta_dic["dataset_date"]:
            print("Built:    %s" %(meta_dic["dataset_date"]))
        if args.raw_out:
            raw_file = args.raw_out
        else:
            raw_file = os.path.abspath(args.out_file) + ".biomart_raw.tmp"
            remove_raw = True
        print("Query BioMart for gene ID - GO ID pairs (can take > 10 min) ... ")
        complete = download_biomart_table(martservice_url, args.dataset, raw_file,
                                          timeout=args.timeout, retries=args.retries)
        if not complete:
            if remove_raw and os.path.exists(raw_file):
                os.remove(raw_file)
            sys.exit("ERROR: BioMart download failed or incomplete (no completion stamp). Try again later, or use --host with an Ensembl mirror / archive host")

    print("Read gene ID - GO ID pairs ... ")
    gid2go_dic, counts_dic = read_biomart_gene2go(raw_file)
    assert gid2go_dic, "no gene ID - GO ID pairs found in BioMart table (check --dataset or --in file)"
    if counts_dic["c_bad"]:
        print("WARNING: %i rows with unexpected GO ID format skipped" %(counts_dic["c_bad"]))

    # Header infos.
    if args.source:
        source = args.source
    elif args.in_file:
        source = "Ensembl BioMart (%s)" %(os.path.basename(args.in_file))
    else:
        source = "Ensembl BioMart"
        if meta_dic["release"]:
            source += ", " + meta_dic["release"]
        source += ", " + args.dataset
        if meta_dic["description"]:
            source += " (%s)" %(meta_dic["description"])
        if meta_dic["host"]:
            source += ", host " + meta_dic["host"]
    if args.date:
        date = args.date
    elif meta_dic["dataset_date"]:
        date = meta_dic["dataset_date"]
    else:
        date = today

    print("Write table to %s ... " %(args.out_file))
    out_open = gzip.open if args.out_file.endswith(".gz") else open
    with out_open(args.out_file, "wt") as f:
        f.write("# source: %s\n" %(source))
        f.write("# date: %s\n" %(date))
        if not args.in_file:
            f.write("# downloaded: %s\n" %(today))
        f.write("gene_id\tgo_ids\n")
        for gid in gid2go_dic:
            f.write("%s\t%s\n" %(gid, ",".join(gid2go_dic[gid])))

    if remove_raw and os.path.exists(raw_file):
        os.remove(raw_file)

    print("")
    print("# genes with GO IDs:          %i" %(counts_dic["c_genes"]))
    print("# genes without GO IDs:       %i (not written)" %(counts_dic["c_genes_no_go"]))
    print("# gene ID - GO ID pairs:      %i" %(counts_dic["c_pairs"]))
    print("Source: %s" %(source))
    print("Date:   %s" %(date))
    print("Output table:\n%s" %(args.out_file))
    print("Use with: rbpbench ... --goa --goa-gene2go-file %s" %(args.out_file))
    print("")


################################################################################

if __name__ == "__main__":
    main()
