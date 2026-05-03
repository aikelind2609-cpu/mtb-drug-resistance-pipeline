
import re, csv, logging
from Bio import SeqIO

logging.basicConfig(filename=snakemake.log[0], level=logging.INFO,
                    format="%(asctime)s %(message)s")

hub_file     = snakemake.input["hub_genes"]
genome_file  = snakemake.input["genome_fasta"]
gff_file     = snakemake.input["gff"]
outgroup     = snakemake.input["outgroup"]
out_mtb      = snakemake.output["mtb_cds"]
out_mbovis   = snakemake.output["mbovis_cds"]

# Read hub genes
hub_genes = []
with open(hub_file) as f:
    for row in csv.DictReader(f):
        hub_genes.append(row["gene_id"].strip())
logging.info(f"Hub genes: {len(hub_genes)}")

# Build Rv -> gene_name from GFF
rv_to_gene = {}
with open(gff_file) as f:
    for line in f:
        if "\tCDS\t" not in line and "\tgene\t" not in line:
            continue
        locus = re.search(r'locus_tag=([^;\s]+)', line)
        gene  = re.search(r'gene=([^;\s]+)', line)
        if locus and gene:
            rv_to_gene[locus.group(1).strip()] = gene.group(1).strip()
logging.info(f"Rv->gene mappings: {len(rv_to_gene)}")

# Load Mtb genome
genome = {}
for rec in SeqIO.parse(genome_file, "fasta"):
    genome[rec.id] = rec.seq

# Parse GFF for CDS coordinates
gene_coords = {}
with open(gff_file) as f:
    for line in f:
        if "\tCDS\t" not in line:
            continue
        parts = line.strip().split("\t")
        if len(parts) < 9:
            continue
        seqid  = parts[0]
        start  = int(parts[3]) - 1
        end    = int(parts[4])
        strand = parts[6]
        locus  = re.search(r'locus_tag=([^;\s]+)', parts[8])
        if not locus:
            continue
        rv = locus.group(1).strip()
        if rv not in hub_genes:
            continue
        if rv not in gene_coords:
            gene_coords[rv] = (seqid, start, end, strand)

logging.info(f"Hub genes found in GFF: {len(gene_coords)}")

# Extract Mtb CDS sequences
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq

mtb_records = []
for rv, (seqid, start, end, strand) in gene_coords.items():
    if seqid not in genome:
        continue
    seq = genome[seqid][start:end]
    if strand == "-":
        seq = seq.reverse_complement()
    trim = (len(seq) // 3) * 3
    seq = seq[:trim]
    if len(seq) < 30:
        continue
    mtb_records.append(SeqRecord(Seq(str(seq)), id=rv, description=""))

SeqIO.write(mtb_records, out_mtb, "fasta")
logging.info(f"Mtb CDS written: {len(mtb_records)}")

# Build M. bovis gene_name -> sequence
mbovis_by_gene = {}
for rec in SeqIO.parse(outgroup, "fasta"):
    m = re.search(r'\[gene=([^\]]+)\]', rec.description)
    if m:
        mbovis_by_gene[m.group(1).strip()] = rec

logging.info(f"M. bovis genes indexed: {len(mbovis_by_gene)}")

# Write M. bovis orthologs matched by gene name
mbovis_records = []
matched = 0
for rv in [r.id for r in mtb_records]:
    gene_name = rv_to_gene.get(rv)
    if not gene_name:
        continue
    if gene_name in mbovis_by_gene:
        rec = mbovis_by_gene[gene_name]
        seq = str(rec.seq)
        trim = (len(seq) // 3) * 3
        seq = seq[:trim]
        mbovis_records.append(SeqRecord(Seq(seq), id=rv, description=""))
        matched += 1

SeqIO.write(mbovis_records, out_mbovis, "fasta")
logging.info(f"M. bovis orthologs matched: {matched}")
