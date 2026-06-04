#!/bin/bash
#SBATCH --partition=fast ############# long, fast, etc.
#SBATCH --ntasks=1 ################### nb of *tasks* to be run in // (usually 1)
#SBATCH --nodes=1 #################### nb of nodes to reserve for each task (usually 1)
#SBATCH --cpus-per-task=8 ############ nb of cpu to reserve for each task
#SBATCH --mem=32G ##################### amount of RAM to reserve for the task
#SBATCH --time=0-08:00 ############### maximal wall clock duration (D-HH:MM)
#SBATCH --job-name=luckystrike_pipeline ### name of the task as displayed in squeue & sacct
#SBATCH --output=../results/outputs/slurm.%j.out
#SBATCH --error=../results/outputs/slurm.%j.err
#SBATCH --mail-user=XXXXXXXXXXXXXXXXXXXX

####################################################################
# PIPELINE LUCKY STRIKE - FULL PIPELINE HgcA + HgcB
# STEPS : hmmsearch → HgcA filter → HgcB filter → hmmalign → pplacer → guppy
####################################################################

echo START : `date`

SAMPLE="Y320" 
datadir="../data"
resultsdir="../results"
scriptsdir="../scripts"

REFPKG="${datadir}/Hg-MATE-Db.v1.ISOCELMAG_HgcA_full.refpkg"
HMM_DB_HGCA="${REFPKG}/Hg-MATE-Db.v1.ISOCELMAG_HgcA_full.hmm"
HMM_DB_HGCB="${datadir}/Hg-MATE-Db.v1.01142021_ISOCELMAG_HgcB.hmm"
STOCKHOLM_REF="${REFPKG}/Hg-MATE-Db.v1.ISOCELMAG_HgcA_full.stockholm"
TAXA_CSV="${REFPKG}/taxa.csv"

MAG_FAA="${datadir}/proteins_${SAMPLE}.faa"

BITSCORE_THRESHOLD=100

# hmmsearch results

HITS_HGCA="${resultsdir}/${SAMPLE}/hmmsearch/HgcA_contigs_hits_${SAMPLE}.tbl"
HITS_HGCB="${resultsdir}/${SAMPLE}/hmmsearch/HgcB_contigs_hits_${SAMPLE}.tbl"

# HgcA filter results

FILTERED_IDS_HGCA="${resultsdir}/${SAMPLE}/filter/HgcA/${SAMPLE}_HgcA_filtered_ids_bitscore${BITSCORE_THRESHOLD}.txt"
FILTERED_FAA_HGCA="${resultsdir}/${SAMPLE}/filter/HgcA/${SAMPLE}_HgcA_filtered_bitscore${BITSCORE_THRESHOLD}.faa"
HGCA_FAA="${resultsdir}/${SAMPLE}/filter/HgcA/${SAMPLE}_HgcA_caphelix${BITSCORE_THRESHOLD}.faa"
HGCA_COORDS="${resultsdir}/${SAMPLE}/filter/HgcA/${SAMPLE}_HgcA_caphelix_coords${BITSCORE_THRESHOLD}.txt"

# HgcB filter results 

FILTERED_IDS_HGCB="${resultsdir}/${SAMPLE}/filter/HgcB/${SAMPLE}_HgcB_filtered_ids_bitscore${BITSCORE_THRESHOLD}.txt"
FILTERED_FAA_HGCB="${resultsdir}/${SAMPLE}/filter/HgcB/${SAMPLE}_HgcB_filtered_bitscore${BITSCORE_THRESHOLD}.faa"
HGCB_FAA="${resultsdir}/${SAMPLE}/filter/HgcB/${SAMPLE}_HgcB_motif${BITSCORE_THRESHOLD}.faa"
HGCB_COORDS="${resultsdir}/${SAMPLE}/filter/HgcB/${SAMPLE}_HgcB_motif_coords${BITSCORE_THRESHOLD}.txt"

# Shared contigs results

SHARED_CONTIGS="${resultsdir}/${SAMPLE}/filter/${SAMPLE}_shared_contigs.txt"
HGCA_SHARED_FAA="${resultsdir}/${SAMPLE}/filter/${SAMPLE}_HgcAB_shared.faa"

# hmmalign results

ALIGNMENT="${resultsdir}/${SAMPLE}/hmmalign/${SAMPLE}_HgcA_aligned.sto"

# pplacer results

JPLACE_OUT="${resultsdir}/${SAMPLE}/pplacer/${SAMPLE}_HgcA_placement.jplace"

# guppy results

SQLITE_DB="${resultsdir}/${SAMPLE}/guppy/${SAMPLE}_HgcA_classify_output"
CLASSIFICATIONS="${resultsdir}/${SAMPLE}/guppy/${SAMPLE}_HgcA_classifications.csv"
TREE_OUT="${resultsdir}/${SAMPLE}/guppy/${SAMPLE}_HgcA_tree.nwk"

# taxonomy results

TAXONOMY_OUT="${resultsdir}/${SAMPLE}/guppy/${SAMPLE}_HgcA_taxonomy.csv"

# folder creation 

mkdir -p "${resultsdir}/${SAMPLE}/hmmsearch"
mkdir -p "${resultsdir}/${SAMPLE}/filter/HgcA"
mkdir -p "${resultsdir}/${SAMPLE}/filter/HgcB"
mkdir -p "${resultsdir}/${SAMPLE}/hmmalign"
mkdir -p "${resultsdir}/${SAMPLE}/pplacer"
mkdir -p "${resultsdir}/${SAMPLE}/guppy"
mkdir -p "${resultsdir}/outputs"

# Modules

module load hmmer
module load pplacer

# pplacer language adaptation

export LC_ALL=C
export LANG=C

####################################################################
# STEP 1 : hmmsearch
####################################################################

# STEP 1a : hmmsearch on HgcA
if [[ ! -f "${HITS_HGCA}" ]]
then
 echo "[$SAMPLE] STEP 1a : hmmsearch on HgcA"
 srun --job-name="HgcA_hmmsearch_${SAMPLE}" --cpus-per-task=8 \
        hmmsearch \
        --tblout "${HITS_HGCA}" \
        --cpu 8 \
        "${HMM_DB_HGCA}" \
        "${MAG_FAA}"
else
    echo "[$SAMPLE] STEP 1a : hmmsearch on HgcA already done, skip"
fi

# STEP 1b : hmmsearch on HgcB
if [[ ! -f "${HITS_HGCB}" ]]
then
 echo "[$SAMPLE] STEP 1b : hmmsearch on HgcB"
 srun --job-name="HgcB_hmmsearch_${SAMPLE}" --cpus-per-task=8 \
        hmmsearch \
        --tblout "${HITS_HGCB}" \
        --cpu 8 \
        "${HMM_DB_HGCB}" \
        "${MAG_FAA}"
else
    echo "[$SAMPLE] STEP 1 : hmmsearch on HgcB already done, skip"
fi

####################################################################
# STEP 2 : HgcA bitscore fiter
####################################################################

# Step 2a : HgcA bitscore filter
if [[ ! -f "${FILTERED_IDS_HGCA}" ]]
then
    echo "[$SAMPLE] STEP 2a : extracting ID bitscore >= ${BITSCORE_THRESHOLD}"
    srun --job-name="bitscore_ids_${SAMPLE}" --cpus-per-task=1 \
        awk -v threshold="${BITSCORE_THRESHOLD}" \
            '!/^#/ && $6 >= threshold { print $1 }' \
            "${HITS_HGCA}" > "${FILTERED_IDS_HGCA}"
else
    echo "[$SAMPLE] STEP 2a : IDs already extracted, skip"
fi
 
if [[ ! -f "${FILTERED_FAA_HGCA}" ]]
then
    echo "[$SAMPLE] STEP 2a : extracting sequences into new FAA"
    srun --job-name="extract_faa_${SAMPLE}" --cpus-per-task=1 \
        awk 'NR==FNR { ids[$1]=1; next }
             /^>/ { keep = (substr($1,2) in ids) }
             keep { print }' \
            "${FILTERED_IDS_HGCA}" "${MAG_FAA}" > "${FILTERED_FAA_HGCA}"
else
    echo "[$SAMPLE] STEP 2a : filtered FAA already present, skip"
fi

# Step 2b : HgcB bitscore filter
if [[ ! -f "${FILTERED_IDS_HGCB}" ]]
then
    echo "[$SAMPLE] STEP 2b : extracting ID bitscore >= ${BITSCORE_THRESHOLD}"
    srun --job-name="bitscore_ids_${SAMPLE}" --cpus-per-task=1 \
        awk -v threshold="${BITSCORE_THRESHOLD}" \
            '!/^#/ && $6 >= threshold { print $1 }' \
            "${HITS_HGCB}" > "${FILTERED_IDS_HGCB}"
else
    echo "[$SAMPLE] STEP 2b : IDs already extracted, skip"
fi
 
if [[ ! -f "${FILTERED_FAA_HGCB}" ]]
then
    echo "[$SAMPLE] STEP 2b : extracting sequences into new FAA"
    srun --job-name="extract_faa_${SAMPLE}" --cpus-per-task=1 \
        awk 'NR==FNR { ids[$1]=1; next }
             /^>/ { keep = (substr($1,2) in ids) }
             keep { print }' \
            "${FILTERED_IDS_HGCB}" "${MAG_FAA}" > "${FILTERED_FAA_HGCB}"
else
    echo "[$SAMPLE] STEP 2b : filtered FAA already present, skip"
fi


####################################################################
# STEP 3 : HgcA cap-helix motif filter
####################################################################
 
if [[ ! -f "${HGCA_FAA}" ]]
then
    echo "[$SAMPLE] STEP 3 : searching HgcA cap-helix motifs"
    srun --job-name="caphelix_${SAMPLE}" --cpus-per-task=1 \
        awk '
        /^>/ {
            if (header != "" && seq != "") {
                if (seq ~ /NVWCAAGK|NVWCASGK|NVWCAGGK|NIWCAAGK|NIWCAGGK|NVWCSAGK/) {
                    print header > "'"${HGCA_FAA}"'"
                    print seq    > "'"${HGCA_FAA}"'"
                    n = split(header, fields, " # ")
                    id     = substr(fields[1], 2)
                    start  = fields[2]
                    end    = fields[3]
                    strand = fields[4]
                    print id "\t" start "\t" end "\t" strand > "'"${HGCA_COORDS}"'"
                }
            }
            header = $0
            seq = ""
        }
        !/^>/ { seq = seq $0 }
        END {
            if (header != "" && seq != "") {
                if (seq ~ /NVWCAAGK|NVWCASGK|NVWCAGGK|NIWCAAGK|NIWCAGGK|NVWCSAGK/) {
                    print header > "'"${HGCA_FAA}"'"
                    print seq    > "'"${HGCA_FAA}"'"
                    n = split(header, fields, " # ")
                    id     = substr(fields[1], 2)
                    start  = fields[2]
                    end    = fields[3]
                    strand = fields[4]
                    print id "\t" start "\t" end "\t" strand > "'"${HGCA_COORDS}"'"
                }
            }
        }
        ' "${FILTERED_FAA_HGCA}"
else
    echo "[$SAMPLE] STEP 3 : cap-helix filter already done, skip"
fi

####################################################################
# STEP 4 : HgcB ferredoxin motif filter
####################################################################
 
if [[ ! -f "${HGCB_FAA}" ]]
then
    echo "[$SAMPLE] STEP 4 : searching HgcB ferredoxin motifs"
    srun --job-name="HgcB_motif_${SAMPLE}" --cpus-per-task=1 \
        awk '
        /^>/ {
            if (header != "" && seq != "") {
                if (seq ~ /CMECGA|CIECGA/) {
                    print header > "'"${HGCB_FAA}"'"
                    print seq    > "'"${HGCB_FAA}"'"
                    n = split(header, fields, " # ")
                    id     = substr(fields[1], 2)
                    start  = fields[2]
                    end    = fields[3]
                    strand = fields[4]
                    print id "\t" start "\t" end "\t" strand > "'"${HGCB_COORDS}"'"
                }
            }
            header = $0
            seq = ""
        }
        !/^>/ { seq = seq $0 }
        END {
            if (header != "" && seq != "") {
                if (seq ~ /CMECGA|CIECGA/) {
                    print header > "'"${HGCB_FAA}"'"
                    print seq    > "'"${HGCB_FAA}"'"
                    n = split(header, fields, " # ")
                    id     = substr(fields[1], 2)
                    start  = fields[2]
                    end    = fields[3]
                    strand = fields[4]
                    print id "\t" start "\t" end "\t" strand > "'"${HGCB_COORDS}"'"
                }
            }
        }
        ' "${FILTERED_FAA_HGCB}"
else
    echo "[$SAMPLE] STEP 4 : HgcB filter already done, skip"
fi

####################################################################
# SUMMARY : number of sequences after filtering
####################################################################

echo ""
echo "[$SAMPLE] ========== FILTER SUMMARY =========="
echo "[$SAMPLE] hmmsearch HgcA hits        : $(wc -l < ${HITS_HGCA})"
echo "[$SAMPLE] bitscore filter HgcA IDs   : $(wc -l < ${FILTERED_IDS_HGCA})"
echo "[$SAMPLE] cap-helix HgcA coords      : $(wc -l < ${HGCA_COORDS})"
echo "[$SAMPLE] hmmsearch HgcB hits        : $(wc -l < ${HITS_HGCB})"
echo "[$SAMPLE] bitscore filter HgcB IDs   : $(wc -l < ${FILTERED_IDS_HGCB})"
echo "[$SAMPLE] HgcB motif coords          : $(wc -l < ${HGCB_COORDS})"
echo "[$SAMPLE] ====================================="
echo ""

####################################################################
# STEP 5 : find shared contigs HgcA/HgcB (Python)
####################################################################

# STEP 5a : find shared contigs

if [[ ! -f "${SHARED_CONTIGS}" ]]
then
    echo "[$SAMPLE] STEP 5 : finding shared contigs HgcA/HgcB"
    srun --job-name="shared_contigs_${SAMPLE}" --cpus-per-task=1 \
        python3 "${scriptsdir}/find_shared_contigs.py" \
        --sample  "${SAMPLE}" \
        --hgca    "${HGCA_COORDS}" \
        --hgcb    "${HGCB_COORDS}" \
        --output  "${SHARED_CONTIGS}"
else
    echo "[$SAMPLE] STEP 5 : shared contigs already found, skip"
fi

# STEP 5b : extract HgcA sequences found in shared contigs

if [[ ! -f "${HGCA_SHARED_FAA}" ]]
then
    echo "[$SAMPLE] STEP 5b : extracting HgcA sequences from shared contigs"
    
    # Extract HgcA IDs from shared_contigs file (column 1, without header)
    tail -n +2 "${SHARED_CONTIGS}" | cut -f1 > \
        "${resultsdir}/${SAMPLE}/filter/${SAMPLE}_HgcA_shared_ids.txt"

    # Extract sequences to FAA
    srun --job-name="extract_shared_${SAMPLE}" --cpus-per-task=1 \
        awk 'NR==FNR { ids[$1]=1; next }
             /^>/ { keep = (substr($1,2) in ids) }
             keep { print }' \
            "${resultsdir}/${SAMPLE}/filter/${SAMPLE}_HgcA_shared_ids.txt" \
            "${HGCA_FAA}" > "${HGCA_SHARED_FAA}"
else
    echo "[$SAMPLE] STEP 5b : shared HgcA FAA already present, skip"
fi


####################################################################
# STEP 6 : hmmalign
####################################################################

if [[ ! -f "${ALIGNMENT}" ]]
then
    echo "[$SAMPLE] STEP 6 : hmmalign"
    srun --job-name="hmmalign_${SAMPLE}" --cpus-per-task=4 \
        hmmalign \
        --trim \
        --mapali "${STOCKHOLM_REF}" \
        --outformat stockholm \
        -o "${ALIGNMENT}" \
        "${HMM_DB_HGCA}" \
        "${HGCA_SHARED_FAA}"
else
    echo "[$SAMPLE] STEP 6 : alignment already present, skip"
fi

####################################################################
# STEP 7 : pplacer
####################################################################
 
if [[ ! -f "${JPLACE_OUT}" ]]
then
    echo "[$SAMPLE] STEP 7 : pplacer"
    srun --job-name="pplacer_${SAMPLE}" --cpus-per-task=8 \
        pplacer \
        --keep-at-most 1 \
        --max-pend 1 \
        -p \
        -c "${REFPKG}" \
        -o "${JPLACE_OUT}" \
        "${ALIGNMENT}"
else
    echo "[$SAMPLE] STEP 7 : placement already present, skip"
fi

####################################################################
# STEP 8 : guppy
####################################################################
 
# Step 8a : rppr prep_db
if [[ ! -f "${SQLITE_DB}" ]]
then
    echo "[$SAMPLE] STEP 8a : rppr prep_db"
    srun --job-name="rppr_${SAMPLE}" --cpus-per-task=4 \
        rppr prep_db \
        --sqlite "${SQLITE_DB}" \
        -c "${REFPKG}"
else
    echo "[$SAMPLE] STEP 8a : SQLite DB already presente, skip"
fi

# Step 8b : guppy classify
if [[ ! -f "${SQLITE_DB}.classified" ]]
then
    echo "[$SAMPLE] STEP 8b : guppy classify"
    srun --job-name="guppy_classify_${SAMPLE}" --cpus-per-task=4 \
        guppy classify \
        -c "${REFPKG}" \
        --pp \
        --sqlite "${SQLITE_DB}" \
        "${JPLACE_OUT}"
    touch "${SQLITE_DB}.classified"
else
    echo "[$SAMPLE] STEP 8b : classification already done, skip"
fi

# Step 8c : guppy to_csv
if [[ ! -f "${CLASSIFICATIONS}" ]]
then
    echo "[$SAMPLE] STEP 8c : guppy to_csv"
    srun --job-name="guppy_csv_${SAMPLE}" --cpus-per-task=4 \
        guppy to_csv \
        --point-mass \
        --pp \
        -o "${CLASSIFICATIONS}" \
        "${JPLACE_OUT}"
else
    echo "[$SAMPLE] STEP 8c : CSV already present, skip"
fi

# Step 8d : guppy tog (tree)
if [[ ! -f "${TREE_OUT}" ]]
then
    echo "[$SAMPLE] STEP 8d : guppy tog (generating tree)"
    srun --job-name="guppy_tog_${SAMPLE}" --cpus-per-task=4 \
        guppy tog \
        --pp \
        -o "${TREE_OUT}" \
        "${JPLACE_OUT}"
else
    echo "[$SAMPLE] STEP 8d : tree already present, skip"
fi

####################################################################
# STEP 9 : taxonomic identification (Python)
####################################################################
 
if [[ ! -f "${TAXONOMY_OUT}" ]]
then
    echo "[$SAMPLE] STEP 9 : identify_sample_taxa.py"
    srun --job-name="taxonomy_${SAMPLE}" --cpus-per-task=1 \
        python3 "${scriptsdir}/identify_sample_taxa.py" \
        --sample          "${SAMPLE}" \
        --classifications "${CLASSIFICATIONS}" \
        --taxa            "${TAXA_CSV}" \
        --output          "${TAXONOMY_OUT}"
else
    echo "[$SAMPLE] STEP 9 : taxonomy already done, skip"
fi

####################################################################
 
echo "[$SAMPLE] PIPELINE COMPLETED !"
echo FINISHED: `date`
