#!/usr/bin/env bash
# Reconstructed command templates; run on actual input files and capture original logs.
set -euo pipefail
mode=${1:-}; shift || true
case "$mode" in
  busco)
    # genome absolute path, local lineage absolute path, output run name, threads
    busco -i "$1" -l "$2" -m genome --metaeuk --offline -o "$3" -c "$4"
    ;;
  quast)
    # genome, output directory, threads (original records; explicit cutting is separate)
    quast.py "$1" --min-contig 500 -o "$2" -t "$3"
    ;;
  mafft)
    # Input locus directory (*.fa); output directory; threads
    mkdir -p "$2"
    for f in "$1"/*.fa; do
      [ -f "$f" ] || { echo "No locus FASTAs" >&2; exit 1; }
      mafft --localpair --maxiterate 1000 --thread "$3" "$f" > "$2/$(basename "$f")" 2> "$2/$(basename "$f").log"
    done
    ;;
  iqtree)
    # concatenation, partitions, output prefix, threads
    iqtree2 -s "$1" -p "$2" -m MFP+MERGE -B 1000 --alrt 1000 -bnni --seed 20261102 -T "$4" --prefix "$3"
    ;;
  gene_trees)
    # Filtered locus dir, output dir, threads. Concatenate Newick results after successful inference.
    mkdir -p "$2"
    : > "$2/gene_trees.nwk"
    for f in "$1"/*.fa; do
      [ -f "$f" ] || { echo "No filtered loci" >&2; exit 1; }
      prefix="$2/$(basename "$f" .fa)"
      iqtree2 -s "$f" -m MFP -B 1000 --seed 20261102 -T "$3" --prefix "$prefix"
      cat "$prefix.treefile" >> "$2/gene_trees.nwk"; printf '\n' >> "$2/gene_trees.nwk"
    done
    ;;
  concordance)
    # reference tree, gene trees, concatenated alignment, output prefix
    iqtree2 -t "$1" --gcf "$2" -s "$3" --scf 100 --seed 20261102 --prefix "$4"
    ;;
  blastp)
    # query and complete subject proteome, output TSV, threads
    # Run in both directions on complete proteomes for RBH.
    makeblastdb -in "$2" -dbtype prot -out "$3.db"
    blastp -query "$1" -db "$3.db" -evalue 1e-5 -outfmt '6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen slen' -out "$3" -num_threads "$4"
    ;;
  *) echo "Usage: $0 {busco|quast|mafft|iqtree|gene_trees|concordance|blastp} ... " >&2;exit 2;;
esac
