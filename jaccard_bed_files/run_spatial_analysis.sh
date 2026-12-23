#!/bin/bash

# ==========================================
# CONFIGURATION: ADJUST SPECIES NAMES HERE
# ==========================================
SPECIES=("rugosa" "alba" "gaudichaudii" "cephalotes" "ridleyi" "watsonii" "radicans" "pubera" "breviuscula" "nervosa" "ciliata" "colorata" "tenerrima" "filiformis" "austro" "tenuis" "riparia" "barbata" "holoschoenoides" "corymbosa")[cite: 7]

# Final output report filename
OUTPUT_FILE="analysis_results.txt"[cite: 7]

# Initialize/clear the output report file
echo "======================================================================" > $OUTPUT_FILE[cite: 7]
echo "   FINAL REPORT: COMBINED ANALYSIS (SPATIAL + SIZE CONSTRAINTS)       " >> $OUTPUT_FILE
echo "======================================================================" >> $OUTPUT_FILE[cite: 7]
echo "Generated on: $(date)" >> $OUTPUT_FILE[cite: 7]
echo "----------------------------------------------------------------------" >> $OUTPUT_FILE[cite: 7]

echo "Starting analysis. The detailed progress will be saved to: $OUTPUT_FILE"[cite: 7]

for sp in "${SPECIES[@]}"; do[cite: 7]
    echo "Processing: $sp..."[cite: 7]
    
    # Check if all required BED files exist before proceeding
    if [ ! -f "${sp}_lard.bed" ] || [ ! -f "${sp}_trim.bed" ] || [ ! -f "${sp}_gag.bed" ]; then[cite: 7]
        echo "🚨 ERROR: BED files for '$sp' were not found in the working directory!"[cite: 7]
        echo -e "\n=== SPECIES: $sp ===\nERROR: Missing files (verify file prefixes)." >> $OUTPUT_FILE[cite: 7]
        echo "----------------------------------------------------------------------" >> $OUTPUT_FILE[cite: 7]
        continue[cite: 7]
    fi

    # Print species header into the report
    echo -e "\n=== SPECIES: $sp ===" >> $OUTPUT_FILE[cite: 7]
    
    # 1. FILE SORTING
    bedtools sort -i ${sp}_lard.bed > ${sp}_lard_sorted.tmp 2>/dev/null[cite: 7]
    bedtools sort -i ${sp}_trim.bed > ${sp}_trim_sorted.tmp 2>/dev/null[cite: 7]
    bedtools sort -i ${sp}_gag.bed  > ${sp}_gag_sorted.tmp 2>/dev/null[cite: 7]
    
    # 2. JACCARD SIMILARITY CALCULATION
    echo "[1/2] Calculating spatial Jaccard index..." >> $OUTPUT_FILE[cite: 7]
    
    echo -n "  LARD vs TRIM: " >> $OUTPUT_FILE[cite: 7]
    bedtools jaccard -a ${sp}_lard_sorted.tmp -b ${sp}_trim_sorted.tmp 2>/dev/null | awk 'NR==2 {print $3}' >> $OUTPUT_FILE[cite: 7]
    
    echo -n "  LARD vs GAG:  " >> $OUTPUT_FILE[cite: 7]
    bedtools jaccard -a ${sp}_lard_sorted.tmp -b ${sp}_gag_sorted.tmp 2>/dev/null | awk 'NR==2 {print $3}' >> $OUTPUT_FILE[cite: 7]
    
    # 3. SIZE DATA PREPARATION
    awk '{print $4 "\tLARD"}' ${sp}_lard_sorted.tmp > ${sp}_sizes.tmp[cite: 7]
    awk '{print $4 "\tTRIM"}' ${sp}_trim_sorted.tmp >> ${sp}_sizes.tmp[cite: 7]
    awk '{print $4 "\tGAG"}'  ${sp}_gag_sorted.tmp  >> ${sp}_sizes.tmp[cite: 7]
    
    # 4. R-BASED STATISTICAL ANALYSIS
    echo -e "\n[2/2] Running size distribution statistical test..." >> $OUTPUT_FILE[cite: 7]
    Rscript -e "
        data_inputs <- read.table('${sp}_sizes.tmp', header=FALSE, col.names=c('Size', 'Class'))[cite: 7]
        
        cat('\n--- Descriptive Statistics (Median and IQR) ---\n')[cite: 7]
        print(aggregate(Size ~ Class, data=data_inputs, FUN=function(x) c(Median=median(x), IQR=IQR(x))))[cite: 7]
        
        kw <- kruskal.test(Size ~ factor(Class), data=data_inputs)[cite: 7]
        cat('\nGlobal P-value (Kruskal-Wallis): ', kw\$p.value, '\n')[cite: 7]
        
        if(kw\$p.value < 0.05) {[cite: 7]
            cat('\nPairwise comparisons (Wilcoxon p-values with Bonferroni correction):\n')[cite: 7]
            print(pairwise.wilcox.test(data_inputs\$Size, data_inputs\$Class, p.adjust.method='bonferroni')\$p.value)[cite: 7]
        }
    " >> $OUTPUT_FILE[cite: 7]
    
    # Cleanup temporary workspace files
    rm ${sp}_lard_sorted.tmp ${sp}_trim_sorted.tmp ${sp}_gag_sorted.tmp ${sp}_sizes.tmp[cite: 7]
    echo "----------------------------------------------------------------------" >> $OUTPUT_FILE[cite: 7]
done[cite: 7]

echo "Completed! Open the '$OUTPUT_FILE' file to inspect the structured outputs."[cite: 7]
