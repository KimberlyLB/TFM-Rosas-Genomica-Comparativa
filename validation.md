# Trazabilidad, verificación y pendientes

| Bloque | Resultados comunicados | Validación requerida |
|---|---|---|
| Integridad | Ensamblajes, BUSCO y anotación | FASTA, GFF3, CDS, proteínas, controles originales, hashes y versiones |
| Filogenia | 1.174 loci comunes; 972 y 1.079 retenidos; 1.671.536 y 1.893.910 sitios | BUSCO full_table y resumen; listas de loci; alineamientos y filtros; matrices, particiones, treefile, iqtree, cfstat y logs |
| RoKSN | Diferencias CDS y flancos | Guía proteica, BLASTp recíproco, ID y GFF3, vecinos, alineamientos, fase y mapa de posiciones |
| RcAP2L | Recuentos por codón e intrón | Ortología, denominadores CDS, alineamientos del intrón y repetición de 481 pb |
| GO | Interpretación funcional preliminar | IDs GO, evidencia, fuente y versión, anotaciones por candidato |
| Pendientes | ASTRAL, sitios genómicos bialélicos, sensibilidad, RcMYB114, NUDX1-1a, LOG | Recuperar salidas existentes o ejecutar con datos reales |

Los TSV de data/reported transcriben tablas y texto del TFM, conservando separadores decimales en las tablas literales. Los resúmenes se normalizaron a números sin separadores de miles. No se han deducido denominadores CDS de RcAP2L. La reconstrucción gráfica reproduce recuentos y densidades, no los alineamientos ni el diseño exacto previo.

## Pruebas
Nueve pruebas unitarias sintéticas y generación de figuras PNG/SVG ejecutadas correctamente. Sintaxis Bash comprobada. No se ejecutó el pipeline externo ni se resolvió Conda. Los casos cubren N50, corte por N, IDs duplicados, anotación, BUSCO, filtros, comparación codificante, gaps fuera de fase y empates RBH. No sustituyen validación biológica.

## Antes de entregar
1. Registrar accesión y versión exacta, URL, fecha, licencia y SHA-256 de cada archivo.
2. Recuperar órdenes originales, versiones, linaje BUSCO, parámetros y semilla.
3. Comparar salidas con cada tabla y figura; documentar discrepancias sin forzar resultados.
4. Conservar matrices y árboles definitivos y variantes con denominadores y coordenadas verificadas; incorporar ASTRAL y análisis genómico tras verificar.
5. Completar proyección cromosómica por fase GFF3, sintenia, GO y sensibilidad. No inventar accesiones.
6. Obtener permisos de redistribución, elegir licencia y visibilidad, y etiquetar la versión definitiva.
