# Genómica comparativa de rosas comerciales · TFM UNIR

Kimberly Verónica Loachamin Bedón. Estudio de cinco recursos de Rosa y Fragaria vesca como grupo externo, con priorización de loci ornamentales.

**Estado:** reconstrucción inicial del código para revisión. Python cuenta con pruebas sintéticas; las órdenes externas son plantillas no ejecutadas con los genomas reales. Las tablas de data/reported son transcripciones del TFM, no salidas recalculadas. No hay FASTA originales ni reproducción completa todavía.

## Estructura

- config/: versiones, panel, parámetros y loci guía. Completar accesiones, URLs, rutas y SHA-256.
- scripts/rosa_tfm.py: calidad, anotación, BUSCO, concatenación, RBH y diferencias en pares alineados.
- scripts/run_external.sh: plantillas QUAST, BUSCO, MAFFT, IQ-TREE y BLASTp.
- scripts/plot_reported.py: reconstrucción gráfica de figuras 6, 8 y 9 desde los recuentos del TFM.
- data/reported/: resultados comunicados; celdas vacías significan no evaluado, nunca cero.
- tests/: nueve pruebas sintéticas.
- docs/validation.md: trazabilidad y pendientes.
- .github/workflows/tests.yml: pruebas de GitHub Actions.

## Preparación

Python 3.11 o posterior. Para gráficos instalar matplotlib. El entorno Conda/Mamba es una propuesta todavía no resuelta.

    python -m unittest discover -s tests -v
    python -m pip install matplotlib
    python scripts/plot_reported.py --out results/figures
    mamba env create -f config/environment.yml
    conda activate rosa-tfm

## 1. Integridad y calidad

Desde la raíz del repositorio sustituir las rutas de ejemplo por las reales:

    mkdir -p results/qc
    python scripts/rosa_tfm.py sha256 data/raw/Old_Blush.fa data/raw/Old_Blush.gff3 > results/qc/manifest.json
    python scripts/rosa_tfm.py qc data/raw/Old_Blush.fa --n-run 10 --min-fragment 500 --json results/qc/old_blush.json
    python scripts/rosa_tfm.py annotation data/raw/Old_Blush.fa data/raw/Old_Blush.gff3 data/raw/Old_Blush.cds.fa data/raw/Old_Blush.faa --json results/qc/old_blush_annotation.json
    bash scripts/run_external.sh quast data/raw/Old_Blush.fa results/quast/Old_Blush 4
    bash scripts/run_external.sh busco data/raw/Old_Blush.fa /ruta/eudicots_odb10 Old_Blush 4

Repetir para los seis recursos. GC usa A/C/G/T como denominador; contrastar con QUAST original. Recuentos GFF3 por fila, IDs FASTA por primer token. Verificar convenciones de transcritos. No comparar directamente N50 de fragmentos y scaffolds.

## 2. Filogenia basada en BUSCO

Usar directorios reales de copia única, mismo linaje y modo. Trabajar en carpetas de salida nuevas:

    python scripts/rosa_tfm.py busco-intersection HapOB=/ruta/HapOB/single_copy_busco_sequences Old_Blush=/ruta/Old_Blush/single_copy_busco_sequences BT=/ruta/BT/single_copy_busco_sequences R_multiflora=/ruta/R_multiflora/single_copy_busco_sequences R_rugosa=/ruta/R_rugosa/single_copy_busco_sequences F_vesca=/ruta/F_vesca/single_copy_busco_sequences --out results/busco_shared
    bash scripts/run_external.sh mafft results/busco_shared results/aligned 4
    python scripts/rosa_tfm.py concat results/aligned --taxa HapOB Old_Blush BT R_multiflora R_rugosa F_vesca --occupancy 0.90 --out results/busco90
    python scripts/rosa_tfm.py concat results/aligned --taxa HapOB Old_Blush BT R_multiflora R_rugosa F_vesca --occupancy 0.80 --out results/busco80
    bash scripts/run_external.sh iqtree results/busco90/matrix.fa results/busco90/partitions.txt results/busco90/tree 4
    bash scripts/run_external.sh iqtree results/busco80/matrix.fa results/busco80/partitions.txt results/busco80/tree 4
    bash scripts/run_external.sh gene_trees results/busco90/loci results/gene_trees90 4
    bash scripts/run_external.sh concordance results/busco90/tree.treefile results/gene_trees90/gene_trees.nwk results/busco90/matrix.fa results/busco90/concordance

Enraizar en F_vesca y verificar RF, concordancia y taxones. El filtro de columnas Python es una reconstrucción; contrastar con trimAl y registros originales. ASTRAL y análisis de sitios bialélicos interensamblajes pendientes.

## 3. Ortología y sustituciones

    mkdir -p results/orthology
    bash scripts/run_external.sh blastp data/raw/Old_Blush.faa data/raw/BT.faa results/orthology/ob_bt.tsv 4
    bash scripts/run_external.sh blastp data/raw/BT.faa data/raw/Old_Blush.faa results/orthology/bt_ob.tsv 4
    python scripts/rosa_tfm.py rbh results/orthology/ob_bt.tsv results/orthology/bt_ob.tsv --out results/orthology/rbh.tsv
    python scripts/rosa_tfm.py compare data/intermediate/ksn_ob_bt_codon.fa --reference OB --target BT --codon --out results/ksn_bt
    python scripts/rosa_tfm.py compare data/intermediate/ksn_ob_bt_flank.fa --reference OB --target BT --out results/ksn_bt_flank

RBH usa el mejor HSP individual con identidad y cobertura bilateral; conserva empates como ambiguos. Requiere proteomas completos. Verificar agregación HSP original. Antes de comparar CDS, verificar sintenia, orientación, fase y correspondencia local. Entradas de compare ya alineadas y curadas. El script devuelve posiciones relativas al alineamiento y secuencia, **no coordenadas cromosómicas**, ni VCF. No inferir selección, causalidad o frecuencias poblacionales de diferencias entre ensamblajes.

## Publicación

Crear un repositorio privado durante revisión. Revisar archivos y permisos de redistribución.

    git init
    git add .
    git status
    git commit -m "Preparar flujo reproducible del TFM"
    git branch -M main
    # Después de crear repositorio y reemplazar URL_REAL:
    # git remote add origin URL_REAL
    # git push -u origin main

No se ha publicado ni aplicado licencia. Decidirla con la autora y su universidad; eliminar rutas privadas y completar documentación antes de hacer público.
