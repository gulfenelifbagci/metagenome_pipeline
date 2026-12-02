#!/bin/bash
# mag_catalog.sh - MAG catalog: one row per MAG (LOGIN NODE, light work)
#   input : 9_MAGs_filtered/MAG_list.tsv, 10_gtdbtk/gtdbtk.bac120.summary.tsv, 12_amrfinder/all_amrfinder.tsv
#   output: binning/mag_master_catalog.tsv
# Columns are found by their header names, so the column order of the inputs does not matter.
# Run:  bash scripts/03_assembly_based/mag_catalog.sh config/pigeon.config

set -euo pipefail
source "$1"

BIN=$BASE/assembly_based/results/binning
LIST=$BIN/9_MAGs_filtered/MAG_list.tsv
GTDB=$BIN/10_gtdbtk/gtdbtk.bac120.summary.tsv
AMR=$BIN/12_amrfinder/all_amrfinder.tsv
OUT=$BIN/mag_master_catalog.tsv

for f in $LIST $GTDB $AMR; do
  [ -s $f ] || { echo "ERROR: missing input $f"; exit 1; }
done

# Files are read in this order: 1 = GTDB, 2 = AMRFinderPlus, 3 = MAG list (one output row per MAG)
awk -F'\t' -v OFS='\t' '
  FNR==1 { f++; split("", h); for (i=1; i<=NF; i++) h[$i]=i
           if (f==3) print "MAG_ID","Sample","Tier","Completeness","Contamination","Genome_Size","Contig_N50","GC_Content",
                           "Phylum","Class","Order","Family","Genus","Species","Novel_species","Closest_ANI",
                           "n_AMR","AMR_genes","AMR_drug_classes","n_STRESS","n_VIRULENCE"
           next }

  f==1 { m=$(h["user_genome"]); n=split($(h["classification"]), t, ";")
         for (i=1; i<=n; i++) tax[m, substr(t[i],1,3)] = substr(t[i],4)     # e.g. tax[m,"g__"]="Alistipes"
         ani[m]=$(h["closest_genome_ani"]); next }

  f==2 { m=$(h["Name"]); ty=$(h["Type"]); cnt[m,ty]++
         if (ty=="AMR") {
           genes[m] = genes[m] (genes[m]=="" ? "" : ",") $(h["Element symbol"])
           c=$(h["Class"]); if (!((m,c) in seen)) { seen[m,c]=1; cls[m] = cls[m] (cls[m]=="" ? "" : ",") c }
         }
         next }

  f==3 { m=$(h["MAG_ID"])
         sp=tax[m,"s__"]; novel = (sp=="" ? "yes" : "no"); if (sp=="") sp=tax[m,"g__"] " sp. (no GTDB species)"
         print m, $(h["Sample"]), $(h["Tier"]), $(h["Completeness"]), $(h["Contamination"]),
               $(h["Genome_Size"]), $(h["Contig_N50"]), $(h["GC_Content"]),
               tax[m,"p__"], tax[m,"c__"], tax[m,"o__"], tax[m,"f__"], tax[m,"g__"], sp, novel, ani[m],
               cnt[m,"AMR"]+0, (genes[m]=="" ? "-" : genes[m]), (cls[m]=="" ? "-" : cls[m]),
               cnt[m,"STRESS"]+0, cnt[m,"VIRULENCE"]+0 }
' $GTDB $AMR $LIST > $OUT.tmp

# Sort rows by person (S6, S7, S13 ...; -V = natural number order), then tier, then MAG
{ head -1 $OUT.tmp; tail -n +2 $OUT.tmp | sort -t $'\t' -k2,2V -k3,3 -k1,1; } > $OUT
rm $OUT.tmp

# ---- Checks and overview ----
echo "MAGs in catalog: $(($(wc -l < $OUT) - 1))  (should equal the rows of MAG_list.tsv)"
echo "MAGs without GTDB taxonomy: $(awk -F'\t' 'NR>1 && $9==""' $OUT | wc -l)  (expected 0)"
echo
awk -F'\t' 'NR>1 { t[$3]++; if ($17>0) a[$3]++; if ($15=="yes") nv[$3]++ }
            END { printf "%-4s %5s %15s %13s\n", "Tier", "MAGs", "with AMR gene", "novel species"
                  for (k in t) printf "%-4s %5d %15d %13d\n", k, t[k], a[k], nv[k] }' $OUT
echo
echo "Per phylum: MAGs / with at least one AMR gene"
awk -F'\t' 'NR>1 { p[$9]++; if ($17>0) a[$9]++ }
            END { for (k in p) printf "  %-22s %3d / %3d\n", k, p[k], a[k] }' $OUT | sort -k2,2nr
echo
echo "Done: $OUT"
