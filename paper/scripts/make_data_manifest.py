#!/usr/bin/env python3
"""Write data_manifest.tsv: the public files behind the benchmarks and pedigree analyses.

usage: make_data_manifest.py OUT.tsv [OLD.tsv]

Each file is looked up at its public address. Its size comes from the server. MD5 is the value
that the source itself publishes (a checksum file, or a checksum stored with the object); "." means
that we found none. SHA-256 is computed here by reading the whole file, for call sets, benchmark
files and region files. Read alignments are 25 to 240 GB each and are not read. OLD.tsv gives
SHA-256 values that are already known, so that they are not computed again.
"""
import base64, binascii, csv, hashlib, re, sys, urllib.request
from concurrent.futures import ThreadPoolExecutor

GIAB = "https://giab.s3.amazonaws.com/"
ONT = "https://ont-open-data.s3.amazonaws.com/giab_2025.01/"
HPRC = "https://human-pangenomics.s3.amazonaws.com/"
CEPH = "https://platinum-pedigree-data.s3.amazonaws.com/data/hifi/mapped/GRCh38/"
AJ, HAN = GIAB + "data/AshkenazimTrio/", GIAB + "data/ChineseTrio/"
KID = {"HG002": "AshkenazimTrio/HG002_NA24385_son", "HG003": "AshkenazimTrio/HG003_NA24149_father",
       "HG004": "AshkenazimTrio/HG004_NA24143_mother", "HG005": "ChineseTrio/HG005_NA24631_son",
       "HG006": "ChineseTrio/HG006_NA24694_father", "HG007": "ChineseTrio/HG007_NA24695_mother"}
CELL = {"HG003": "PAY87794", "HG004": "PAY87778", "HG005": "PAW87816", "HG006": "PAY77227", "HG007": "PAY12990"}
STL = HPRC + "submissions/61E64CC7-3281-4387-B428-C284F65B84EE--WASHU_PED_DATA/DeepConsensus/blood/"

files = []           # group, individual, used for, address, address of a checksum file
def add(group, who, use, url, md5=None): files.append((group, who, use, url, md5))

# Reads
S2 = "/PacBio_CCS_15kb_20kb_chemistry2/GRCh38/"
add("reads", "HG002", "HiFi calls on GRCh38, network training; sampled to 60%",
    GIAB + "data/" + KID["HG002"] + S2 + "HG002.SequelII.merged_15kb_20kb.pbmm2.GRCh38.haplotag.10x.bam",
    GIAB + "data/" + KID["HG002"] + S2 + "md5.in")
for s, d, x in (("HG002", "48x", "CHM13v2.0"), ("HG003", "46x", "GRCh38-GIABv3"), ("HG004", "36x", "GRCh38-GIABv3")):
    b = GIAB + "data/" + KID[s] + "/PacBio_HiFi-Revio_20231031/"
    add("reads", s, "HiFi calls on " + ("T2T-CHM13v2.0" if s == "HG002" else "GRCh38"),
        f"{b}{s}_PacBio-HiFi-Revio_20231031_{d}_{x}.bam", b + "checksums.md5")
for s, p in (("HG005", "HG005_NA24631_son"), ("HG006", "HG006_NA24694-huCA017E_father"), ("HG007", "HG007_NA24695-hu38168_mother")):
    u = f"{HAN}{p}{S2}GIAB_5mC_CpG/{s}.GRCh38.deepvariant.haplotagged.bam"
    add("reads", s, "HiFi calls on GRCh38" + ("; sampled to 55%" if s == "HG005" else ""), u, u + ".md5")
add("reads", "HG002", "ONT calls on GRCh38, network training; sampled to 60%",
    "https://storage.googleapis.com/deepvariant/ont-case-study-testdata/HG002_R104_sup_merged.50x.bam")
for s, c in (("HG002", "PAW70337"), *CELL.items()):
    b = f"{ONT}basecalling/sup/{s}/{c}/"
    add("reads", s, "ONT calls on " + ("T2T-CHM13v2.0" if s == "HG002" else "GRCh38"), b + "calls.sorted.bam", b + "md5sums.txt")
for m in ("m64043_200128_181438", "m64043_200201_000449", "m64043_200202_062937"):
    u = f"{HPRC}working/HPRC_PLUS/NA19240/raw_data/PacBio_HiFi/{m}.ccs.bam"
    add("reads", "NA19240", "HiFi calls on GRCh38", u, u + ".md5")
add("reads", "NA19240", "ONT calls on GRCh38", HPRC + "working/HPRC_PLUS/NA19240/raw_data/nanopore/dorado0.7.2_sup4.1.0_5mCG_5hmCG/"
    "03_14_23_R1041_NA19240_1_dorado0.7.2_sup4.1.0_5mCG_5hmCG.bam")
for s, ms in (("PAN010", "m64043_210416_171718 m64043_210418_021436 m64043_210420_151018 m64043_210421_224017"),
              ("PAN011", "m64136_210506_183715 m64136_210508_020125 m64136_210509_092431 m64136_210510_164711"),
              ("PAN027", "m64136_210423_181015 m64136_210425_000914 m64136_210426_185548 m64136_210428_005505"),
              ("PAN028", "m64136_210429_180938 m64136_210501_013313 m64136_210503_174237 m64136_210505_005712")):
    for m in ms.split(): add("reads", s, "HiFi calls on GRCh38 (St. Louis pedigree, blood)", f"{STL}{s}.MGISTL-{s}.{m}.dc.q20.fastq.gz")
for s, f in (("NA12877", "39.06%"), ("NA12878", "39.40%"), ("NA12879", ""), ("NA12886", ""), ("NA12891", ""), ("NA12892", "70.26%")):
    add("reads", s, "HiFi calls on GRCh38 (CEPH 1463, blood)" + (f"; sampled to {f}" if f else ""), f"{CEPH}{s}.GRCh38.haplotagged.bam")

# Call sets of other tools
for s, u in (("HG002", AJ + "analysis/PacBio_pbsv_05212019/HG002_GRCh38.pbsv.vcf.gz"),
             ("HG003", AJ + "analysis/PacBio_CCS_15kb_20kb_chemistry2_10312019/pbsv/pbsv_HG003_SequelII.GRCh38.vcf.gz"),
             ("HG004", AJ + "analysis/PacBio_CCS_15kb_20kb_chemistry2_10312019/pbsv/pbsv_HG004_SequelII.GRCh38.pbsv.vcf.gz"),
             ("HG005", HAN + "analysis/PacBio_pbsv_05212019/HG005_GRCh38.pbsv.vcf.gz"),
             ("HG005", HAN + "analysis/PacBio_CCS_15kb_20kb_chemistry2_12072020/HG005/HG005.GRCh38.pbsv.vcf.gz"),
             ("HG007", HAN + "analysis/PacBio_deepvariant_gatk_pbsv_08282020/HG007/HG007.GRCh38.pbsv.vcf.gz")):
    add("call sets", s, "pbsv, archived by GIAB", u)
for s, c in CELL.items(): add("call sets", s, "Clair3 1.0.8, same flowcell", f"{ONT}analysis/wf-human-variation/sup/{s}/{c}/output/SAMPLE.wf_snp.vcf.gz")
for s, c in (("HG002", "PAW70337"), ("HG005", "PAW87816")):
    add("call sets", s, "Sniffles2 2.0.7", f"{ONT}analysis/wf-human-variation/sup/{s}/{c}/output/SAMPLE.wf_sv.vcf.gz")
for s in ("HG002", "HG005", "NA19240"):
    for t, n in (("sawfish", "Sawfish 0.12.4"), ("pbsv", "pbsv 2.9.0"), ("sniffles", "Sniffles2 2.2"), ("cutesv", "cuteSV 2.1.0"), ("delly", "Delly 1.2.6")):
        add("call sets", s, n + ", HiFi, released by the HPRC", f"{HPRC}submissions/759B21AD-0ED8-4640-A433-7C92A57EA3D3--UW_EEE_SV_Calls/GRCh38/{s}/{s}.{t}.vcf.gz")

# Benchmarks, assemblies and regions
for s, p in KID.items():
    b = f"{GIAB}release/{p}/NISTv4.2.1/GRCh38/{s}_GRCh38_1_22_v4.2.1_benchmark"
    add("benchmarks", s, "small variants, GIAB v4.2.1", b + ".vcf.gz")
    add("benchmarks", s, "small variants, GIAB v4.2.1, regions", b + ("_noinconsistent.bed" if s in ("HG002", "HG003", "HG004") else ".bed"))
g = GIAB + "release/" + KID["HG002"]
for f in ("HG002_GRCh38_CMRG_SV_v1.00.vcf.gz", "HG002_GRCh38_CMRG_SV_v1.00.bed"):
    add("benchmarks", "HG002", "structural variants in medically relevant genes, v1.00", f"{g}/CMRG_v1.00/GRCh38/StructuralVariant/{f}")
for f in ("vcf.gz", "bed"):
    add("benchmarks", "HG002", "structural variants in medically relevant genes, v0.01",
        f"{AJ}analysis/NIST_HG002_medical_genes_SV_benchmark_v0.01/HG002_GRCh38_difficult_medical_gene_SV_benchmark_v0.01.{f}")
for f in ("GIABTR.HG002.benchmark.trfinfo.vcf.gz", "HG002_GRCh38_TandemRepeats_v1.0.bed.gz"):
    add("benchmarks", "HG002", "tandem repeats", f"{g}/TandemRepeats_v1.0/GRCh38/{f}", f"{g}/TandemRepeats_v1.0/GRCh38/checksums.md5")
for s in ("HG002", "HG005", "NA19240"):
    for f in ("dip.vcf.gz", "dip.bed"):
        add("benchmarks", s, "structural variants, dipcall on the HPRC year-1 assembly",
            f"{HPRC}working/HPRC_PLUS/{s}/assemblies/year1_f1_assembly_v2_genbank/assembly_qc/dipcall/{s}.f1_assembly_v2_genbank.{f}")
R2 = HPRC + "submissions/DC27718F-5F38-43B0-9A78-270F395F13E8--INT_ASM_PRODUCTION/"
for s in ("HG005", "NA19240"):
    for h in ("pat", "mat"): add("assemblies", s, "HPRC release 2", f"{R2}{s}/assemblies/freeze_2/{s}_{h}_hprc_r2_v1.0.1.fa.gz")
for h in ("pat", "mat"):
    add("assemblies", "HG002", "T2T-Q100 v1.1", f"{HPRC}T2T/HG002/assemblies/hg002v1.1.{h}.fasta.gz")
    add("assemblies", "HG005", "chain file to GRCh38", f"{R2}HG005/assemblies/freeze_2/annotation/chains/minigraph-cactus/HG005_{h}_hprc_r2_v1.0.1_vs_GRCh38.chain.gz")
add("references", "GRCh38", "alignment and calling", "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/references/GRCh38/GRCh38_GIABv3_no_alt_analysis_set_maskedGRC_decoys_MAP2K3_KMT2C_KCNJ18.fasta.gz")
add("references", "T2T-CHM13v2.0", "alignment and calling", HPRC + "T2T/CHM13/assemblies/analysis_set/chm13v2.0.fa.gz")
for f in ("LowComplexity/GRCh38_AllTandemRepeats.bed.gz", "LowComplexity/GRCh38_AllTandemRepeatsandHomopolymers_slop5.bed.gz",
          "SegmentalDuplications/GRCh38_segdups.bed.gz", "Union/GRCh38_alllowmapandsegdupregions.bed.gz"):
    add("regions", "GRCh38", "GIAB stratifications v3.3", GIAB + "release/genome-stratifications/v3.3/GRCh38@all/" + f)

def open_url(url, head=False):
    return urllib.request.urlopen(urllib.request.Request(url, method="HEAD" if head else "GET"), timeout=120)

known = {}
if len(sys.argv) > 2:
    known = {r["address"]: r["sha256"] for r in csv.DictReader(open(sys.argv[2]), delimiter="\t") if r["sha256"] != "."}

def look(row):
    group, who, use, url, sums = row
    name = url.rsplit("/", 1)[1]
    try:
        h = open_url(url, head=True).headers
        size, md5 = h["Content-Length"], "."
        if sums:                                        # the source's own checksum file
            text = open_url(sums).read().decode()
            for line in text.splitlines():
                m = re.match(r"([0-9a-f]{32})\b", line.strip())
                if m and (line.split()[-1].rsplit("/", 1)[-1].lstrip("*") == name): md5 = m[1]
        if md5 == ".":                                  # a checksum stored with the object
            m = re.search(r"md5:([0-9a-f]{32})", h.get("x-amz-meta-s3cmd-attrs", ""))
            g = re.search(r"md5=([^,\s]+)", ",".join(h.get_all("x-goog-hash") or []))
            tag = h.get("ETag", "").strip('"')
            if m: md5 = m[1]
            elif g: md5 = binascii.hexlify(base64.b64decode(g[1])).decode()
            elif re.fullmatch(r"[0-9a-f]{32}", tag): md5 = tag   # objects sent in one piece: ETag is the MD5
        sha = known.get(url, ".")
        if group != "reads" and sha == ".":
            s, m5, n = hashlib.sha256(), hashlib.md5(), 0
            with open_url(url) as r:
                while block := r.read(1 << 20): s.update(block); m5.update(block); n += len(block)
            if n != int(size): raise ValueError(f"read {n} of {size} bytes")
            if md5 not in (".", m5.hexdigest()): raise ValueError(f"MD5 {m5.hexdigest()} is not the published {md5}")
            sha = s.hexdigest()
        return [group, who, use, name, size, md5, sha, url]
    except Exception as e:
        print(f"{url}: {e}", file=sys.stderr); return None

with ThreadPoolExecutor(12) as pool: rows = list(pool.map(look, files))
with open(sys.argv[1], "w") as out:
    print("group", "individual", "used_for", "file", "bytes", "md5_from_source", "sha256", "address", sep="\t", file=out)
    for r in rows:
        if r: print(*r, sep="\t", file=out)
bad = rows.count(None)
print(f"{len(rows) - bad} files written, {bad} failed")
sys.exit(bool(bad))
