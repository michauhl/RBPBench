#!/usr/bin/env python3
"""
Build covariance models for the HTR-SELEX stem-loop motifs (Jolma et al. 2020).

CISBP-RNA only provides the sequence part of these motifs, so the stem is lost.
The authors' stem-loop models (SLMs) describe the loop by a position weight
matrix (Supplemental Table S3) and the stem by the frequencies of all 16 base
combinations at the paired positions (Supplemental Table S4). Paired positions
are the symmetric pairs (i, L+1-i); the stem length is taken from the authors'
base-pairing files (basepairingInfo.zip) and checked against the Watson-Crick
+ GU fraction of the pair matrices.

Sequences are drawn from these distributions, written as a Stockholm alignment
whose SS_cons line marks the stem, and turned into a calibrated covariance
model with cmbuild + cmcalibrate.

Only models that passed the HTR-SELEX read test are built (see DROP_SEEDS below
and motif_db_check/stem_loop_cm_eval.tsv).

Usage: build_stem_loop_cms.py SRC_DIR OUT_CM OUT_TSV [N_SEQS] [N_PARALLEL]
  SRC_DIR   folder with Supplemental_Tables_S1-S8.xlsx and basepairingInfo.zip
            (get them with download_sources.sh)
  OUT_CM    covariance models of version "4" (Rfam models are prepended by the
            caller, this file holds the stem-loop models only)
  OUT_TSV   table of built models, read by build_motif_db_4.py

"""

import argparse
import concurrent.futures as cf
import os
import random
import re
import subprocess
import tempfile
import xml.etree.ElementTree as ET
import zipfile


BASES = "ACGU"
PAIRS = [b1 + b2 for b1 in BASES for b2 in BASES]
CANONICAL_PAIRS = {"AU", "UA", "GC", "CG", "GU", "UG"}
XLSX_NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
XLSX_REL_ID = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"
CMCALIBRATE_CPUS = 3

# Models dropped because they did not reach 10-fold enrichment in the HTR-SELEX
# read test, see stem_loop_cm_eval.tsv.
DROP_SEEDS = {
    ("TGACTT40NGGT", "NUGKUGUUGUAGN"),         # DAZ1, 3.8x
    ("TACCTC40NATT", "GCGCAAGAGC"),            # RBMY1F, 0.6x
    ("TAGCCA40NTAT", "NGGGUCUNAUUUUUAAN"),     # HNRNPCL1, 1.8x
    ("TGAATG40NGTAG", "SCAGGUAUUAUGS"),        # ZC3H12B, 4.8x
}


################################################################################

def get_column_index(cell_ref):
    """
    Get 1-based column index of an xlsx cell reference.

    >>> get_column_index("A1"), get_column_index("Z7"), get_column_index("AB12")
    (1, 26, 28)

    """
    col_idx = 0
    for char in re.match("[A-Z]+", cell_ref).group():
        col_idx = col_idx * 26 + ord(char) - 64
    return col_idx


################################################################################

def read_in_xlsx_sheets(xlsx_file, wanted):
    """
    Read in sheets of an xlsx file whose names start with one of wanted.

    Returns dictionary:
    sheet name (first 2 characters) -> list of rows (lists of cell values)

    """
    xlsx_zip = zipfile.ZipFile(xlsx_file)

    shared_strings = []
    if "xl/sharedStrings.xml" in xlsx_zip.namelist():
        shared_strings = ["".join(t.text or "" for t in si.iter(XLSX_NS + "t"))
                          for si in ET.fromstring(xlsx_zip.read("xl/sharedStrings.xml"))]
    rel_dic = {rel.get("Id"): rel.get("Target") for rel in ET.fromstring(xlsx_zip.read("xl/_rels/workbook.xml.rels"))}

    sheets_dic = {}
    for sheet in ET.fromstring(xlsx_zip.read("xl/workbook.xml")).iter(XLSX_NS + "sheet"):
        name = sheet.get("name")
        if not name.startswith(tuple(wanted)):
            continue
        sheet_file = rel_dic[sheet.get(XLSX_REL_ID)].lstrip("/")
        sheet_file = sheet_file if sheet_file.startswith("xl/") else "xl/" + sheet_file
        rows = []
        for row in ET.fromstring(xlsx_zip.read(sheet_file)).iter(XLSX_NS + "row"):
            cells = []
            for cell in row.iter(XLSX_NS + "c"):
                col_idx = get_column_index(cell.get("r"))
                while len(cells) < col_idx - 1:
                    cells.append("")
                value = cell.find(XLSX_NS + "v")
                value = value.text if value is not None else ""
                if cell.get("t") == "s" and value:
                    value = shared_strings[int(value)]
                cells.append((value or "").strip())
            rows.append(cells)
        sheets_dic[name[:2]] = rows

    return sheets_dic


################################################################################

def get_motif_blocks(rows, labels):
    """
    Split a sheet into (key, info, label -> values) motif blocks. Only blocks
    with all labels are returned.

    >>> rows = [["X", "TTAG40NTGG", "s", "bar", "b1", "SLM", "i1", "i2", "i3"],
    ...         ["A", "0.1", "0.2", ""], ["C", "1", "2"], ["B", "5"]]
    >>> get_motif_blocks(rows, ["A", "C"])
    [[('X', 'TTAG40NTGG', 's', 'bar', 'b1'), ('SLM', 'i1', 'i2', 'i3'), {'A': [0.1, 0.2], 'C': [1.0, 2.0]}]]
    >>> get_motif_blocks(rows, ["A", "G"])
    []

    """
    blocks = []
    current = None

    for row in rows:
        cells = [x.strip() for x in row]
        if len(cells) > 6 and re.match(r"^[A-Z0-9]+$", cells[0] or "") and re.match(r"^[ACGT]+40N", cells[1] or ""):
            current = [tuple(cells[:5]), tuple(cells[5:9]), {}]
            blocks.append(current)
        elif current is not None and cells and cells[0] in labels:
            values = [float(x) for x in cells[1:] if x != ""]
            if values and cells[0] not in current[2]:
                current[2][cells[0]] = values

    return [block for block in blocks if len(block[2]) == len(labels)]


################################################################################

def read_in_bp_percentages(bp_path):
    """
    Read in the authors' base-pairing files (zip file or folder).

    Returns dictionary:
    (barcode, seed) -> list of base pairing percentages (one per stem pair, outermost last)

    """
    bp_dic = {}
    bp_zip = zipfile.ZipFile(bp_path) if bp_path.endswith(".zip") else None
    names = bp_zip.namelist() if bp_zip else [os.path.join(bp_path, f) for f in os.listdir(bp_path)]

    for name in names:
        file_name = os.path.basename(name)
        if not file_name.endswith(".BP.percent") or file_name.startswith("."):
            continue
        match = re.match(r"(.+?)_([ACGT]+40N[ACGT]+)_([A-Z]+)_([ACGUNRYKMSWBDHV]+)_m(\d)_c(\S+?)\.svg", file_name)
        if not match:
            continue
        text = bp_zip.read(name).decode() if bp_zip else open(name).read()
        bp_dic[(match.group(2), match.group(4))] = [float(x) for x in text.split()]

    return bp_dic


################################################################################

def read_in_stem_loop_models(xlsx_file, bp_path):
    """
    Read in stem-loop models (except DROP_SEEDS), with stem length and
    canonical base pair fractions.

    Returns list of model dictionaries (sorted by gene, primary motif first, seed).

    """
    sheets_dic = read_in_xlsx_sheets(xlsx_file, ("S3", "S4"))
    loop_blocks_dic = {tuple(b[0]): b for b in get_motif_blocks(sheets_dic["S3"], BASES)}
    pair_blocks_dic = {tuple(b[0]): b for b in get_motif_blocks(sheets_dic["S4"], PAIRS)}
    bp_dic = read_in_bp_percentages(bp_path)
    models = []

    for key, (_, info, pwm_dic) in loop_blocks_dic.items():
        barcode_seed = (key[1], key[3])
        if key not in pair_blocks_dic or barcode_seed in DROP_SEEDS:
            continue
        pair_freqs_dic = pair_blocks_dic[key][2]
        motif_len = len(pwm_dic["A"])
        n_pair_pos = (motif_len + 1) // 2
        if len(pair_freqs_dic["AA"]) != n_pair_pos or barcode_seed not in bp_dic:
            continue
        pairs = [{p: pair_freqs_dic[p][i] for p in PAIRS} for i in range(n_pair_pos)]
        canonical = [sum(v for p, v in pair_dic.items() if p in CANONICAL_PAIRS) for pair_dic in pairs]
        bp_percs = bp_dic[barcode_seed]
        stem_len = len(bp_percs)
        max_dev = max(abs(bp_percs[i] / 100 - canonical[stem_len - 1 - i]) for i in range(stem_len))
        assert max_dev < 0.02, "stem of %s %s does not match basepairingInfo (%.3f)" %(key[0], key[3], max_dev)
        models.append(dict(gene=key[0], barcode=key[1], batch=key[2], seed=key[3], mtype=info[1],
                           length=motif_len, stem=stem_len, canon=canonical,
                           pwm=[[pwm_dic[b][i] for b in BASES] for i in range(motif_len)],
                           pairs=pairs))

    models.sort(key=lambda m: (m["gene"], m["mtype"] != "Primary", m["seed"]))

    return models


################################################################################

def sample_sequences(model, n_seqs, rng):
    """
    Draw n_seqs sequences (DNA letters) from a stem-loop model: stem positions
    i and L-1-i from the pair frequencies, loop positions from the loop matrix.

    >>> model = {"length": 5, "stem": 2, "pairs": [{p: int(p == "GC") for p in PAIRS}] * 2,
    ...          "pwm": [None, None, [0, 0, 0, 1], None, None]}
    >>> sample_sequences(model, 2, random.Random(1))
    ['GGTCC', 'GGTCC']

    """
    motif_len, stem_len = model["length"], model["stem"]
    seqs = []

    for _ in range(n_seqs):
        seq = [None] * motif_len
        for i in range(stem_len):
            pair = rng.choices(PAIRS, weights=[model["pairs"][i][p] for p in PAIRS])[0]
            seq[i], seq[motif_len - 1 - i] = pair[0], pair[1]
        for j in range(stem_len, motif_len - stem_len):
            seq[j] = rng.choices(BASES, weights=model["pwm"][j])[0]
        seqs.append("".join(seq).replace("U", "T"))

    return seqs


################################################################################

def write_stockholm(name, seqs, stem_len, motif_len, out_file):
    """
    Write sequences as Stockholm alignment, stem of stem_len pairs as SS_cons.

    >>> out_file = os.path.join(tempfile.mkdtemp(), "a.sto")
    >>> write_stockholm("M1", ["GGTCC", "GCACC"], 2, 5, out_file)
    >>> print(open(out_file).read(), end="")
    # STOCKHOLM 1.0
    <BLANKLINE>
    #=GF ID M1
    <BLANKLINE>
    seq1            GGTCC
    seq2            GCACC
    #=GC SS_cons    <<.>>
    //

    """
    ss_cons = "<" * stem_len + "." * (motif_len - 2 * stem_len) + ">" * stem_len
    name_width = len(str(len(seqs))) + 14

    with open(out_file, "w") as f:
        f.write("# STOCKHOLM 1.0\n\n#=GF ID %s\n\n" %(name))
        for i, seq in enumerate(seqs):
            f.write("%-*s %s\n" %(name_width, "seq%i" %(i + 1), seq))
        f.write("%-*s %s\n//\n" %(name_width, "#=GC SS_cons", ss_cons))


################################################################################

def run_cmd(cmd):
    """Run command (list), assert success."""
    proc = subprocess.run(cmd, capture_output=True, text=True)
    assert proc.returncode == 0, "%s\n%s" %(" ".join(cmd), (proc.stdout + proc.stderr)[-2000:])


################################################################################

def build_cm(job):
    """
    Build + calibrate covariance model (job: (accession, Stockholm file, CM file)).
    RBPBench reads the ACC line, so it is added after the NAME line.

    """
    acc, sto_file, cm_file = job
    run_cmd(["cmbuild", "-F", "-n", acc, cm_file, sto_file])

    lines = []
    with open(cm_file) as f:
        for line in f:
            lines.append(line)
            if line.startswith("NAME"):
                lines.append("ACC      %s\n" %(acc))
    with open(cm_file, "w") as f:
        f.write("".join(lines))

    run_cmd(["cmcalibrate", "--cpu", str(CMCALIBRATE_CPUS), cm_file])

    return acc


################################################################################

def get_loop_consensus(model):
    """
    Get most likely base of each model position (loop matrix).

    >>> get_loop_consensus({"pwm": [[.1, .7, .1, .1], [.4, .3, .2, .1]]})
    'CA'

    """
    return "".join(BASES[max(range(4), key=lambda j: probs[j])] for probs in model["pwm"])


################################################################################

def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("src_dir", help="Folder with Supplemental_Tables_S1-S8.xlsx and basepairingInfo.zip")
    parser.add_argument("out_cm", help="Output covariance models file")
    parser.add_argument("out_tsv", help="Output models table")
    parser.add_argument("n_seqs", nargs="?", type=int, default=5000, help="Sequences sampled per model (default: %(default)s)")
    parser.add_argument("n_parallel", nargs="?", type=int, default=4, help="Models built in parallel (default: %(default)s)")
    args = parser.parse_args()

    xlsx_file = os.path.join(args.src_dir, "Supplemental_Tables_S1-S8.xlsx")
    bp_file = os.path.join(args.src_dir, "basepairingInfo.zip")
    assert os.path.exists(xlsx_file), "%s not found (download it from the paper's supplement)" %(xlsx_file)
    models = read_in_stem_loop_models(xlsx_file, bp_file)

    tmp_dir = tempfile.mkdtemp()
    jobs, rows = [], []
    gene_count_dic = {}
    for model in models:
        gene_count_dic[model["gene"]] = gene_count_dic.get(model["gene"], 0) + 1
        acc = "%s_SLM%i" %(model["gene"], gene_count_dic[model["gene"]])
        sto_file = os.path.join(tmp_dir, acc + ".sto")
        # Seeded per motif, so adding or dropping one does not change the others.
        rng = random.Random("%s|%s|%s" %(model["gene"], model["barcode"], model["seed"]))
        write_stockholm(acc, sample_sequences(model, args.n_seqs, rng), model["stem"], model["length"], sto_file)
        jobs.append((acc, sto_file, os.path.join(tmp_dir, acc + ".cm")))
        motif_type = model["mtype"].lower()
        rows.append([acc, model["gene"], get_loop_consensus(model), str(model["length"]), str(model["stem"]),
                     model["seed"], model["barcode"], model["batch"], motif_type,
                     "stem-loop model, %i bp stem + %i nt loop, HTR-SELEX seed %s (%s motif)"
                     %(model["stem"], model["length"] - 2 * model["stem"], model["seed"], motif_type)])

    with cf.ThreadPoolExecutor(args.n_parallel) as executor:
        list(executor.map(build_cm, jobs))

    with open(args.out_cm, "w") as f_out:
        for _, _, cm_file in jobs:
            with open(cm_file) as f:
                f_out.write(f.read())
    with open(args.out_tsv, "w") as f:
        f.write("motif_id\trbp\tconsensus\tlength\tstem_pairs\tseed\tbarcode\tbatch\tmotif_type\tcomment\n")
        for row in rows:
            f.write("\t".join(row) + "\n")

    print("%i stem-loop covariance models -> %s" %(len(rows), args.out_cm))
    for row in rows:
        print("  %-13s %-7s %-22s %i bp stem" %(row[0], row[1], row[2], int(row[4])))


################################################################################

if __name__ == "__main__":
    main()
