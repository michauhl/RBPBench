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
Build a gene infos table (gene ID, gene name, gene synonyms, gene biotype,
gene description) from Ensembl BioMart, in the format of the bundled
rbpbench/content/ensembl_gene_infos.biomart.GRCh38.p14.tsv.gz (used by
rbpbench to annotate target genes, e.g. target_region_annotations.tsv):

# source: Ensembl BioMart, Ensembl Genes 116, hsapiens_gene_ensembl (Human genes (GRCh38.p14)), host www.ensembl.org
# date: 2026-04-29
# downloaded: 2026-12-23
gene_id	gene_name	gene_synonyms	gene_type	gene_description
ENSG00000000003	TSPAN6	T245;TM4SF6;TSPAN-6	protein_coding	tetraspanin 6 [Source:HGNC Symbol;Acc:HGNC:11858]
...

Gene synonyms (one BioMart row per synonym) are joined with ";"
(duplicates removed), empty fields are written as "-". "# key: value" header lines are skipped by rbpbench.
The BioMart query is sent with completionStamp="1", incomplete downloads
are detected and retried (--retries).

Examples:

Latest Ensembl release (human):
biomart_get_gene_infos_table.py --out ensembl_gene_infos.biomart.tsv.gz

Fixed Ensembl release via archive host:
biomart_get_gene_infos_table.py --host https://jun2026.archive.ensembl.org --out ensembl116_gene_infos.tsv.gz

From already downloaded BioMart TSV (columns: gene ID, gene name, synonym, biotype, description):
biomart_get_gene_infos_table.py --in biomart_raw.tsv --out ensembl_gene_infos.biomart.tsv.gz

"""

ATTRIBUTES = ["ensembl_gene_id", "external_gene_name", "external_synonym", "gene_biotype", "description"]


################################################################################

def setup_argument_parser():
    """Setup argparse parser."""
    p = argparse.ArgumentParser(add_help=False,
                                prog="biomart_get_gene_infos_table.py",
                                description="Build gene infos table (gene name, synonyms, biotype, description) from Ensembl BioMart",
                                formatter_class=argparse.MetavarTypeHelpFormatter)
    p.add_argument("-h", "--help",
                   action="help",
                   help="Print help message")
    p.add_argument("--out",
                   dest="out_file",
                   type=str,
                   metavar='str',
                   required=True,
                   help="Output table file (.gz for gzipped output)")
    p.add_argument("--dataset",
                   dest="dataset",
                   type=str,
                   metavar='str',
                   default="hsapiens_gene_ensembl",
                   help="BioMart dataset (default: hsapiens_gene_ensembl)")
    p.add_argument("--host",
                   dest="host",
                   type=str,
                   metavar='str',
                   default="https://www.ensembl.org",
                   help="Ensembl BioMart host, e.g. archive host for fixed release (default: https://www.ensembl.org)")
    p.add_argument("--in",
                   dest="in_file",
                   type=str,
                   metavar='str',
                   default=False,
                   help="Use already downloaded BioMart TSV (with header, columns as in ATTRIBUTES) instead of querying BioMart")
    p.add_argument("--date",
                   dest="date",
                   type=str,
                   metavar='str',
                   default=False,
                   help="Date (YYYY-MM-DD) written into \"# date:\" header line (default: BioMart dataset build date, else today)")
    p.add_argument("--timeout",
                   dest="timeout",
                   type=int,
                   metavar='int',
                   default=3600,
                   help="BioMart query timeout in seconds (default: 3600)")
    p.add_argument("--retries",
                   dest="retries",
                   type=int,
                   metavar='int',
                   default=2,
                   help="Number of retries for failed / incomplete downloads (default: 2)")
    return p


################################################################################

def get_biomart_url(host):
    """
    Return BioMart martservice URL for host.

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
    Return BioMart XML query for gene infos.

    >>> q = get_biomart_query_xml("hsapiens_gene_ensembl")
    >>> 'completionStamp="1"' in q, '<Attribute name="external_synonym"/>' in q
    (True, True)

    """
    attr_xml = "".join('<Attribute name="%s"/>' %(a) for a in ATTRIBUTES)
    return ('<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query>'
            '<Query virtualSchemaName="default" formatter="TSV" header="1" uniqueRows="1" completionStamp="1">'
            '<Dataset name="%s" interface="default">%s</Dataset></Query>' %(dataset, attr_xml))


################################################################################

def get_biomart_meta_infos(martservice_url, dataset, timeout=120):
    """
    Get Ensembl release name and dataset infos (description, build date)
    from BioMart registry + dataset list (empty values if not available).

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

def get_last_line(in_file):
    """Return last non-empty line of file (stripped)."""
    with open(in_file, "rb") as f:
        f.seek(0, os.SEEK_END)
        size = f.tell()
        f.seek(max(0, size - 4096))
        tail = f.read().decode("utf-8", errors="replace")
    lines = [l.strip() for l in tail.splitlines() if l.strip()]
    return lines[-1] if lines else ""


################################################################################

def download_biomart_table(martservice_url, dataset, raw_file,
                           timeout=3600, retries=2):
    """
    Download gene infos from BioMart into raw_file. Check for completion
    stamp ("[success]" last line). Return True if complete.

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

def read_biomart_gene_infos(raw_file):
    """
    Read BioMart gene infos TSV (header line, columns: gene ID, gene name,
    synonym, biotype, description; one row per synonym). Return ordered
    dictionary gene ID -> [gene name, synonyms list, biotype, description].

    >>> import tempfile
    >>> tmp = tempfile.NamedTemporaryFile("w", suffix=".tsv", delete=False)
    >>> _ = tmp.write("Gene stable ID\\tGene name\\tGene Synonym\\tGene type\\tGene description\\n"
    ...               "G1\\tN1\\tS1\\tprotein_coding\\tdesc 1\\nG1\\tN1\\tS2\\tprotein_coding\\tdesc 1\\n"
    ...               "G1\\tN1\\tS1\\tprotein_coding\\tdesc 1\\nG2\\t\\t\\tlncRNA\\t\\n[success]\\n")
    >>> tmp.close()
    >>> d = read_biomart_gene_infos(tmp.name)
    >>> d["G1"], d["G2"]
    (['N1', ['S1', 'S2'], 'protein_coding', 'desc 1'], ['', [], 'lncRNA', ''])
    >>> os.remove(tmp.name)

    """
    gid2infos_dic = {}
    f_open = gzip.open if raw_file.endswith(".gz") else open
    with f_open(raw_file, "rt") as f:
        for i, line in enumerate(f):
            line = line.rstrip("\r\n")
            if i == 0 or not line.strip() or line.strip() == "[success]":
                continue
            cols = line.split("\t")
            cols += [""] * (5 - len(cols))
            gid, name, syn, btype, desc = [c.strip() for c in cols[:5]]
            if not gid:
                continue
            if gid not in gid2infos_dic:
                gid2infos_dic[gid] = [name, [], btype, desc]
            if syn and syn not in gid2infos_dic[gid][1]:
                gid2infos_dic[gid][1].append(syn)
    return gid2infos_dic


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
        for k, d in [("release", "Release"), ("description", "Dataset"), ("dataset_date", "Built")]:
            if meta_dic[k]:
                print("%s: %s" %(d, meta_dic[k]))
        raw_file = os.path.abspath(args.out_file) + ".biomart_raw.tmp"
        remove_raw = True
        print("Query BioMart for gene infos ... ")
        if not download_biomart_table(martservice_url, args.dataset, raw_file,
                                      timeout=args.timeout, retries=args.retries):
            if os.path.exists(raw_file):
                os.remove(raw_file)
            sys.exit("ERROR: BioMart download failed or incomplete (no completion stamp). Try again later, or use --host with an Ensembl mirror / archive host")

    gid2infos_dic = read_biomart_gene_infos(raw_file)
    assert gid2infos_dic, "no gene infos found in BioMart table (check --dataset or --in file)"

    if args.in_file:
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
    date = args.date if args.date else (meta_dic["dataset_date"] if meta_dic["dataset_date"] else today)

    print("Write table to %s ... " %(args.out_file))
    out_open = gzip.open if args.out_file.endswith(".gz") else open
    with out_open(args.out_file, "wt") as f:
        f.write("# source: %s\n" %(source))
        f.write("# date: %s\n" %(date))
        if not args.in_file:
            f.write("# downloaded: %s\n" %(today))
        f.write("gene_id\tgene_name\tgene_synonyms\tgene_type\tgene_description\n")
        for gid, (name, syns, btype, desc) in gid2infos_dic.items():
            # Empty fields as "-" (as in bundled table).
            f.write("%s\t%s\t%s\t%s\t%s\n" %(gid, name if name else "-", ";".join(syns) if syns else "-",
                                                btype if btype else "-", desc if desc else "-"))
    if remove_raw and os.path.exists(raw_file):
        os.remove(raw_file)

    print("# genes: %i (with synonyms: %i)" %(len(gid2infos_dic), sum(1 for v in gid2infos_dic.values() if v[1])))
    print("Source: %s" %(source))
    print("Date:   %s" %(date))
    print("Output table:\n%s" %(args.out_file))


################################################################################

if __name__ == "__main__":
    main()
