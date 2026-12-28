import argparse
import csv
import gzip
import math
from pathlib import Path
import pysam
from Bio.Seq import Seq
from denovonear.__main__ import load_genes, load_gencode, load_mutation_rates
from denovonear.site_specific_rates import SiteRates

####################Site-level missense mutation rates####################
# 1. References and output fields
OUT = Path("output")
GTF = "ref/gencode.v38.annotation.gtf"
FA = "ref/GRCh38.p13.genome.fa"
GENES = "data/genes_115_denovonear.tsv"
BASES = set("ACGT")
COMP = str.maketrans("ACGT", "TGCA")

OP = ("Gene ENSEMBL_TRANSCRIPT ENSEMBL_PROTEIN CHROM POS REF ALT Variant_ID Strand Trinucleotide "
      "CDS_position AA_position AA_ref AA_alt mu_snp Genome_build")
QC = ("Table_title Gene ENSEMBL_TRANSCRIPT ENSEMBL_PROTEIN CHROM Strand Strand_sign CDS_length "
      "Raw_SiteRates_candidates Strict_missense_candidates Excluded_candidates Stop_lost_candidates "
      "Other_nonmissense_candidates Denovonear_raw_missense_rate SiteRates_raw_missense_rate "
      "Strict_missense_rate Excluded_rate Excluded_fraction Observed_total Observed_matched Raw_rate_QC Strand_QC Status")
EX = ("Table_title Gene ENSEMBL_TRANSCRIPT CHROM POS REF ALT Variant_ID Strand CDS_position "
      "AA_position Codon_ref Codon_alt AA_ref AA_alt Consequence mu_snp")
MISS = "Table_title Gene CHROM POS REF ALT Variant_ID Reason"

def read(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def write(name, header, rows):
    with (OUT / name).open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)

def stable(x):
    return x.strip().split(".")[0]

def require(ok, msg):
    if not ok:
        raise ValueError(msg)

# 2. Match transcripts, gene-level rates and observed SNVs
def inputs():
    tx = load_genes(GENES)
    sel = read("data/selected_transcripts_115.tsv")
    rates = read(OUT / "denovonear_transcript_rates_115.tsv")
    ids = {r["Gene"]:(stable(r["ENSEMBL_TRANSCRIPT"]),stable(r["ENSEMBL_PROTEIN"])) for r in sel}
    mu = {r["transcript_id"]:10**float(r["missense_rate"]) for r in rates}
    require(len(sel)==len(rates)==len(ids)==115 and tx.keys()==ids.keys()==mu.keys(), "Gene set mismatch")

    obs = {g:set() for g in ids}
    for g,(t,p) in ids.items():
        require(tx[g]==[t] and t.startswith("ENST") and p.startswith("ENSP") and 0<mu[g]<1, f"Check {g}")

    for r in read("data/observed_unique_SNVs_115.tsv"):
        g, c, pos = r["Gene"], r["CHROM"].removeprefix("chr"), int(r["POS"])
        a, b = r["REF"].upper(), r["ALT"].upper()
        key = (c,pos,a,b)
        require(g in obs and a in BASES and b in BASES and a!=b and key not in obs[g], f"Check {g} {key}")
        obs[g].add(key)

    require(sum(map(len,obs.values()))==966, "Check the deposited 966-SNV QC set")
    return tx, ids, mu, obs

# 3. Verify genomic alleles and translate nucleotide substitutions
def export(g, t, protein, ref, model, expected, observed, writer):
    cds, tid = str(t.cds_sequence).upper(), stable(t.name)
    require(cds and len(cds)%3==0 and set(cds)<=BASES, f"{g}: invalid CDS")
    c = str(t.chrom).removeprefix("chr")
    chrom = next((s for s in (str(t.chrom),c,"chr"+c) if s in ref.references),None)
    require(chrom, f"{g}: missing chromosome")

    sites = SiteRates(t,model)["missense"]
    total = float(sites.get_summed_rate())
    seen, matched, strands = set(), set(), set()
    keep, drop, excluded = [], [], []

    for s in sites:
        i, rate = int(s["pos"]), float(s["prob"])
        a, b = str(s["ref"]).upper(), str(s["alt"]).upper()
        require(int(s["offset"])==0 and 0<=i<len(cds) and 0<rate<1 and a in BASES and b in BASES and a!=b,
                f"{g}: invalid site {s}")

        pos = int(t.get_position_on_chrom(i,0))
        context = ref.fetch(chrom,pos-2,pos+1).upper()
        require(len(context)==3 and set(context)<=BASES, f"{g}: invalid context at {pos}")

        r = context[1]
        strand = "+" if r==cds[i] else "-"
        strands.add(strand)
        require(len(strands)==1 and cds[i] in (r,r.translate(COMP)) and a in (r,cds[i]),
                f"{g}: reference mismatch at {pos}")

        alt = b if a==r else b.translate(COMP)
        coding_alt = alt if strand=="+" else alt.translate(COMP)
        key, vid = (c,pos,r,alt), f"{c}:{pos}:{r}:{alt}"
        require(key not in seen and r!=alt, f"{g}: invalid or duplicate {vid}")
        seen.add(key)

        j, k = divmod(i,3)
        codon = cds[3*j:3*j+3]
        new = codon[:k]+coding_alt+codon[k+1:]
        aa, ab = str(Seq(codon).translate()), str(Seq(new).translate())

        if aa!=ab and "*" not in (aa,ab):
            keep.append(rate)
            writer.writerow([g,tid,protein,*key,vid,strand,context,i+1,j+1,aa,ab,format(rate,".17g"),"GRCh38"])
            if key in observed:
                matched.add(key)
        else:
            kind = "SYNONYMOUS_OR_STOP_RETAINED" if aa==ab else "STOP_GAINED"
            if aa=="*" and ab!="*":
                kind = "STOP_LOST" if 3*j==len(cds)-3 else "INTERNAL_STOP_LOST"
            drop.append(rate)
            excluded.append(["SiteRates_excluded_nonmissense",g,tid,*key,vid,strand,i+1,j+1,
                             codon,new,aa,ab,kind,rate])

    # 4. Verify mutation probability conservation
    require(seen, f"{g}: empty candidate set")
    raw, strict, removed = math.fsum(keep+drop), math.fsum(keep), math.fsum(drop)
    require(math.isclose(raw,total,rel_tol=1e-8,abs_tol=1e-15) and
            math.isclose(raw,strict+removed,rel_tol=1e-10,abs_tol=1e-15), f"{g}: rate mismatch")

    ok = math.isclose(raw,expected,rel_tol=1e-7,abs_tol=1e-14)
    stops = sum(row[-2]=="STOP_LOST" for row in excluded)
    other = len(drop)-stops
    status = "FAIL_RATE" if not ok else ("REVIEW_NONMISSENSE" if other else "PASS")

    row = ["SiteRates_115Gene_QC",g,tid,protein,c,strand,1 if strand=="+" else -1,len(cds),
           len(seen),len(keep),len(drop),stops,other,expected,raw,strict,removed,removed/raw,
           len(observed),len(matched),"PASS" if ok else "FAIL","PASS",status]
    return row, excluded, observed-matched

# 5. Generate the mutation opportunity set and QC tables
def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output",type=Path,default=OUT/"AllPossibleMissenseSNVs_115_GRCh38.tsv.gz")
    path = parser.parse_args().output
    tx, ids, mu, obs = inputs()
    model, db = load_mutation_rates(None), load_gencode(tx,GTF,FA)
    path.parent.mkdir(parents=True,exist_ok=True)
    tmp = Path(str(path)+".partial")
    qc, excluded, missing = [], [], []

    try:
        with pysam.FastaFile(FA) as ref, gzip.open(tmp,"wt",newline="") as f:
            w = csv.writer(f,delimiter="\t",lineterminator="\n")
            w.writerow(OP.split())

            for g in sorted(ids):
                tid, protein = ids[g]
                matches = [t for t in db[g].transcripts if stable(t.name)==tid]
                require(len(matches)==1,f"{g}: expected one matching transcript")
                row, ex, lost = export(g,matches[0],protein,ref,model,mu[g],obs[g],w)
                qc.append(row)
                excluded.extend(ex)

                for key in sorted(lost):
                    missing.append(["SiteRates_missing_observed",g,*key,":".join(map(str,key)),
                                    "NOT_IN_STRICT_MISSENSE_BACKGROUND"])

        write("SiteRates_115Gene_QC.tsv",QC,qc)
        write("SiteRates_115_Excluded.tsv",EX,excluded)
        write("SiteRates_115_MissingObserved.tsv",MISS,missing)
        require(not missing and all(r[-1]=="PASS" for r in qc),"QC failed. See output/SiteRates_115*.tsv")
        tmp.replace(path)
        print(f"{len(qc)} genes, {sum(r[9] for r in qc)} strict missense candidates")

    finally:
        tmp.unlink(missing_ok=True)

if __name__=="__main__":
    main()
