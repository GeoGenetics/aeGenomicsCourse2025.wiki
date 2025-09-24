# Ancient Environmental Prokaryotic Genomics: Hands-on Session

In this tutorial, we will replicate some of the current analytical workflows for ancient prokaryotic metagenomes. By the end of this tutorial, you should be able to:
- Pre-process sequencing reads.
- Map reads to a reference database.
- Perform quality filtering on alignments.
- Assess post-mortem DNA damage patterns.
- Carry out functional profiling of an ancient metagenomic sample.



The main data processing is organized in four bash scripts to be submited via `sbatch`:

```bash
ls -lrt /projects/course_3/data/day4/2025/scripts/
total 192
-rw-r--r--. 1 ngm902 comp-prj-course_3 2749 Sep 20 14:27 01_dereplication.sh
-rw-r--r--. 1 ngm902 comp-prj-course_3 2018 Sep 20 14:58 02_mapping.sh
-rw-r--r--. 1 ngm902 comp-prj-course_3 2240 Sep 20 16:28 03_filterbam.sh
-rw-r--r--. 1 ngm902 comp-prj-course_3 2080 Sep 20 16:59 04_damage.sh
```

Disclaimer: Although the dataset we will be working with is not very large, some steps are computationally intensive. Processing all samples in full would take longer than ideal in this context, so you may encounter a bit of “magic” along the way.


###  Step 0: Setting the Stage

We will begin by preparing the folder structure for today’s session and linking the raw data that we will use as input. For convenience, we will re-use the raw sequencing reads from day1.

Navigate to your group directory

```bash
cd /projects/course_3/scratch/[group/kuid]
```

Create a dedicated directory for Day 4


```bash
mkdir -p day4
cd day4
```

Instead of duplicating the raw data, we will create a symbolic link to the FASTQ files generated on Day 1. This ensures consistency and avoids unnecessary data duplication:

```bash
ln -s /projects/course_3/data/day1/fastq/ fastq
```

And we'll create, again, a `sample.list` file with all sample names (I know you know how to do it!).


Since the scripts may need some modifications, let's also copy them in our working directoy.

```bash
cp -r /projects/course_3/data/day4/2025/scripts .
```

Now, your working directory (day4) should contain a symbolic link named fastq, which points to the folder containing the input sequencing reads, the sample names list, and the needed scripts for the data processing. 



## Step 1 | Extension and de-replication

In order to save some time, let's first send the job and, while it runs, see what's going on step-by-step. 

Before sending the job let's take a look at the first one (`01_dereplication.sh`), focusing first on the "User-defined variables".

- Where are we getting the data from?
- Which samples are we going to be processing?
- Where are we going to save te outputs?

After adjusting whatever is necessary, well submit the job:

```bash
sbatch scripts/01_dereplication.sh
```

Ok, while it runs let's check what is going on.


Our approach for analysing ancient microbial data is a bit different from what is the norm in the field. After QC'ing our sequences we follow the following steps:

```
qc -> extension -> dereplication -> dereplicated-extended-informed-filtering-of-trimmed-reads -> mapping
```


We can check the initial number of reads and size distribution of the starting fastq files:


```bash
# We'll start an interactive session
srun -A teaching --reservation=aeGenomics2025 --cpus-per-task=1 --mem=10G --time=01:00:00 --pty bash

# Load seqkit
module load seqkit

seqkit stats -j 5 -T fastq/PRI-TJPGK-CATN-112-114.fq.gz
# file	format	type	num_seqs	sum_len	min_len	avg_len	max_len
# fastq/PRI-TJPGK-CATN-112-114.fq.gz	FASTQ	DNA	4999602	252220897	30	50.4	81

```

One of the first steps we do is to extend the reads by doing very gentle assemblies using a k-mer approach with [Tadpole](https://archive.jgi.doe.gov/data-and-tools/software-tools/bbtools/bb-tools-user-guide/tadpole-guide/).

```bash

tadpole.sh -Xmx10G \
        k=17 \ # k-mer length
        qin=33 \
        in="${TRIM}" \
        out="${EXTENDED}" \
        mode=extend \
        ibb=f \
        prefilter=0 \
        el=100 er=100 \ # maximum extension allowed
        threads=5 \
        overwrite=true \
        trimends=9 \ # trim ends before extending
        ecc=f ecco=f \
        conservative=t \ 
        ignorebadquality

```


Then we remove duplicates:

```bash
seqkit rmdup -j 5 -s -o "${EXTENDED_DEREP}" "${EXTENDED}"
```

And finally filter the original qc'd reads using the names from the dereplicated-extended ones:

```bash
filterbyname.sh \
        in=results/trim/PRI-TJPGK-CATN-112-114.trim.fq.gz \
        out=resulst/dereplicated/PRI-TJPGK-CATN-112-114.derep.fastq.gz \
        names=${OUT_DIR}/extended/PRI-TJPGK-CATN-112-114.extended.derep.fq.gz \
        qin=33 \
        threads=5 \
        overwrite=t \
        include=t
```


Once finished, we can discuss the number and length distribution of the extended super-reads, dereplicated super-reads, and qc'd + de-replicated

```bash
seqkit stats -j 5 -T results/extended/PRI-TJPGK-CATN-112-114.extended.fq.gz 

seqkit stats -j 5 -T results/extended/PRI-TJPGK-CATN-112-114.extended.derep.fq.gz 

seqkit stats -j 5 -T results/dereplicated/PRI-TJPGK-CATN-112-114.derep.fastq.gz 

```


This is a relativelly light processing, and the overall processing time should have taken something around to 7 min. You can check your's with:

```bash
sacct -j [job-id] --format=JobID,JobName,Elapsed,TotalCPU,UserCPU,SystemCPU,State
#        JobID    JobName    Elapsed   TotalCPU    UserCPU  SystemCPU      State 
# ------------ ---------- ---------- ---------- ---------- ---------- ---------- 
# 40205703     read_exte+   00:07:03  31:51.904  30:55.028  00:56.875  COMPLETED 
# 40205703.ba+      batch   00:07:03  31:51.904  30:55.028  00:56.875  COMPLETED

```


## Step 2: Reads mapping

The next step is the mapping. We'll again submit the job and then check what's going on while it runs, but we need some additional considerations.

(1) Do we need to adjust any of the user-defined variable within the script?

(2) This is a significanly more computationally intense step. The processing of all samples would take around 1h 20min, based on my test processing:

```bash
sacct -j 40205726 --format=JobID,JobName,Elapsed,TotalCPU,UserCPU,SystemCPU,State
#        JobID    JobName    Elapsed   TotalCPU    UserCPU  SystemCPU      State 
# ------------ ---------- ---------- ---------- ---------- ---------- ---------- 
# 40205726     reads_map+   01:18:57   05:14:56   02:36:41   02:38:15  COMPLETED 
# 40205726.ba+      batch   01:18:57   05:14:56   02:36:41   02:38:15  COMPLETED 
```
so we need to consider reducing the processing to a single sample. This can be easily done by adding `#` in front of the sample names we want to be ignored while reading the file within the loop.



Once ready, we can submit it:

```bash
sbatch scripts/02_mapping.sh
```




We'll map our de-replicated reads against a curated DB using Bowtie2 with special parameters. The desired ones for ancient data are `-k 1000 -D 15 -R 2 -N 1 -L 22 -i S,1,1.5 --np 1 --mp 1,1 --rdg 0,1 --rfg 0,1 --score-min L,0,-0.1`, but in this exercise we'll use a modified version to speed it up. 

```bash
# Mapping with Bowtie2
bowtie2 -p 8 -k 100 \
    -N 1 -D 5 -R 1 -L 22 -i S,0,2.50 \
    --np 1 --mp "1,1" --rdg "0,1" --rfg "0,1" --score-min "L,0,-0.1" \
    -x /projects/course_3/data/day4/db/aegenomics.db \
    -q results/dereplicated/PRI-TJPGK-CATN-112-114.derep.fastq.gz --no-unal \
    | samtools view -F 4 -b -o results/mapping/PRI-TJPGK-CATN-112-114.unsorted.bam
```


There's a lot going on in this last command. First, with <b>-k</b> we ask for 100 alignments per read. This is because many of those reads are going to be mapping equally well to multiple references. We can adjust the % identity in <b>--score-min "L,0,-0.1"</b>, where the -0.1 == 90, 0.05 == 95%
We will do a fast search by using <b>-N 1 -D 5 -R 1 -L 22 -i S,0,2.50</b>. Those are the preset parameters for a fast search in Bowtie2, but with the difference that we are using <b>-N 1</b> to allow a mismatch in the seed to increase sensitivity.

The part <b>-i S,0,2.5</b> sets the interval function f to f(x) = 1 + 2.5 * sqrt(x), where x is the read length. It means how many seed substrings will generate.

This is just an example for the tutorial, in real life you might want to use:

+ recommended, good compromise between sensitivity, specificity and speed: <b>-D 15 -R 2 -N 1 -L 22 -i S,1,1.15 --np 1 --mp "1,1" --rdg "0,1" --rfg "0,1" --score-min "L,0,-0.1"</b>

+ faster: <b>-D 10 -R 2 -N 1 -L 22 -i S,0,2.50 --np 1 --mp "1,1" --rdg "0,1" --rfg "0,1" --score-min "L,0,-0.1"</b>

+ more sensitive, but ~10X slower: <b>-D 15 -R 2 -N 1 -L 20 -i S,1,1.15  --np 1 --mp "1,1" --rdg "0,1" --rfg "0,1" --score-min "L,0,-0.1"</b>

+ super sensitive, but ~20X slower (Reduce -L if you want to be more sensitive): <b>-D 15 -R 3 -N 1 -L 20 -i S,1,0.5  --np 1 --mp "1,1" --rdg "0,1" --rfg "0,1" --score-min "L,0,-0.1"</b>



We sort the BAM by coordinates to then remove the mapping duplicates.

```bash
# Soort by coordinates
samtools sort -@ 5 -m 5G \
    -o results/mapping/PRI-TJPGK-CATN-112-114.sorted.bam \
    results/mapping/PRI-TJPGK-CATN-112-114.unsorted.bam

# Remove duplicates
picard MarkDuplicates \
        -INPUT results/mapping/PRI-TJPGK-CATN-112-114.sorted.bam \
        -OUTPUT results/mapping/PRI-TJPGK-CATN-112-114.sorted.rmdup.bam \
        -METRICS_FILE results/mapping/PRI-TJPGK-CATN-112-114.rmdup.metrics \
        -ASO coordinate \
        -VALIDATION_STRINGENCY LENIENT \
        -MAX_FILE_HANDLES_FOR_READ_ENDS_MAP 1000 \
        -MAX_RECORDS_IN_RAM 25000000 \
        -REMOVE_DUPLICATES TRUE

```



## Step 3: alignments and references filtering.


Now is time to remove some noise. As we set `-k 100` for the mapping step, we will have lots of unspecific mappings. Also we will have references with uneven coverage or that the reads are clumped in a few regions. 



```bash


# Reassign
filterBAM reassign \
    -r /projects/course_3/data/day4/misc/aegenomics.db.len.map \
    --bam results/mapping/PRI-TJPGK-CATN-112-114.sorted.rmdup.bam \
    -o results/filterbam/PRI-TJPGK-CATN-112-114.reassigned.bam \
    -t 8 -m 5G \
    -i 0 -A 92 -n 3 -l 30 -s 0.9

# INFO ::: 2025-09-21 15:29:05 ::: Using filterBAM version: 2.0.0
# INFO ::: 2025-09-21 15:29:05 ::: Temporary directory: /maps/projects/course_3/scratch/ngm902/tmps5kaq8oe
# INFO ::: 2025-09-21 15:29:05 ::: Checking BAM file status
# INFO ::: 2025-09-21 15:29:05 ::: ::: Found 2,689 reference sequences
# INFO ::: 2025-09-21 15:29:05 ::: ::: BAM index not found. Indexing...
# INFO ::: 2025-09-21 15:29:14 ::: ::: BAM file looks good.
# INFO ::: 2025-09-21 15:29:14 ::: Resolving multi-mapping reads...
# INFO ::: 2025-09-21 15:29:14 ::: ::: Loading BAM file
# INFO ::: 2025-09-21 15:29:14 ::: ::: IO Threads: 1 | Processing Threads: 8
# INFO ::: 2025-09-21 15:29:14 ::: ::: Found 2,689 reference sequences
# INFO ::: 2025-09-21 15:29:14 ::: ::: Removing references with less than 3 reads...
# INFO ::: 2025-09-21 15:29:14 ::: ::: Kept 61,158,546 alignments                 
# INFO ::: 2025-09-21 15:29:14 ::: ::: Keeping 2,496 references
# INFO ::: 2025-09-21 15:29:14 ::: ::: Creating reference chunks with uniform read amounts...
# INFO ::: 2025-09-21 15:29:14 ::: ::: ::: Created 8 chunks                       
# INFO ::: 2025-09-21 15:29:14 ::: ::: Extracting reads from BAM file...
# INFO ::: 2025-09-21 15:30:31 ::: ::: Collecting results...                      
# INFO ::: 2025-09-21 15:30:55 ::: ::: ::: Removed 0 references without alignments
# INFO ::: 2025-09-21 15:30:55 ::: ::: Indexing references...
# INFO ::: 2025-09-21 15:30:55 ::: ::: Indexing reads...
# INFO ::: 2025-09-21 15:31:01 ::: ::: Allocating data...
# INFO ::: 2025-09-21 15:31:01 ::: ::: Allocating data...
# INFO ::: 2025-09-21 15:31:25 ::: ::: References: 2,496 | Reads: 2,945,835 | Alignments: 54,994,583
# INFO ::: 2025-09-21 15:31:25 ::: ::: Initializing data structures...
# INFO ::: 2025-09-21 15:31:30 ::: ::: Reassigning reads until convergence
# INFO ::: 2025-09-21 15:31:47 ::: ::: Iter: 1 - R: 49,859,469 | U: 1,054,519 | NU: 1,968,695 | L: 5,135,114
# INFO ::: 2025-09-21 15:31:49 ::: ::: Iter: 2 - R: 1,618,363 | U: 1,966,199 | NU: 2,496,135 | L: 3,516,751
# INFO ::: 2025-09-21 15:31:50 ::: ::: Iter: 3 - R: 300,851 | U: 2,493,639 | NU: 2,700,961 | L: 3,215,900
# INFO ::: 2025-09-21 15:31:52 ::: ::: Iter: 4 - R: 160,397 | U: 2,698,465 | NU: 2,847,731 | L: 3,055,503
# INFO ::: 2025-09-21 15:31:53 ::: ::: Iter: 5 - R: 17,705 | U: 2,845,235 | NU: 2,865,215 | L: 3,037,798
# INFO ::: 2025-09-21 15:31:54 ::: ::: Iter: 6 - R: 40,636 | U: 2,862,719 | NU: 2,897,072 | L: 2,997,162
# INFO ::: 2025-09-21 15:31:55 ::: ::: Iter: 7 - R: 1,258 | U: 2,894,576 | NU: 2,898,317 | L: 2,995,904
# INFO ::: 2025-09-21 15:31:56 ::: ::: Iter: 8 - R: 8,387 | U: 2,895,821 | NU: 2,906,649 | L: 2,987,517
# INFO ::: 2025-09-21 15:31:57 ::: ::: Iter: 9 - R: 10,316 | U: 2,904,153 | NU: 2,916,965 | L: 2,977,201
# INFO ::: 2025-09-21 15:31:58 ::: ::: Iter: 10 - R: 25,203 | U: 2,914,469 | NU: 2,942,168 | L: 2,951,998
# INFO ::: 2025-09-21 15:31:59 ::: ::: Iter: 11 - R: 454 | U: 2,939,672 | NU: 2,942,622 | L: 2,951,544
# INFO ::: 2025-09-21 15:32:00 ::: ::: Iter: 12 - R: 8 | U: 2,940,126 | NU: 2,942,630 | L: 2,951,536
# INFO ::: 2025-09-21 15:32:01 ::: ::: Iter: 13 - R: 5 | U: 2,940,134 | NU: 2,942,635 | L: 2,951,531
# INFO ::: 2025-09-21 15:32:03 ::: ::: Iter: 14 - R: 5,431 | U: 2,940,139 | NU: 2,948,066 | L: 2,946,100
# INFO ::: 2025-09-21 15:32:04 ::: ::: Iter: 15 - R: 0 | U: 2,945,570 | NU: 2,948,066 | L: 2,946,100
# INFO ::: 2025-09-21 15:32:04 ::: ::: ::: No more alignments to remove. Stopping.
# INFO ::: 2025-09-21 15:32:04 ::: ::: References: 1,600 | Reads: 2,945,835 | Alignments: 2,946,100
# INFO ::: 2025-09-21 15:32:04 ::: ::: Unique mapping reads: 2,945,570 | Multimapping reads: 265
# INFO ::: 2025-09-21 15:32:04 ::: ::: Mapping back indices...
# INFO ::: 2025-09-21 15:32:05 ::: ::: Calculating reads per subject...
# INFO ::: 2025-09-21 15:32:05 ::: ::: Removing references with less than 3...
# INFO ::: 2025-09-21 15:32:05 ::: ::: Total refs/reads combination: 2,945,665
# INFO ::: 2025-09-21 15:32:05 ::: ::: Total references: 1,269
# INFO ::: 2025-09-21 15:32:05 ::: ::: Creating filtered set...
# INFO ::: 2025-09-21 15:32:07 ::: ::: ::: Keeping 1,269 references
# INFO ::: 2025-09-21 15:32:08 ::: ::: Writing to BAM file...
# INFO ::: 2025-09-21 15:32:08 ::: ::: Getting reference names and lengths...
# INFO ::: 2025-09-21 15:32:08 ::: ::: Creating new header...
# INFO ::: 2025-09-21 15:32:08 ::: ::: Creating reference chunks with uniform read amounts...
# INFO ::: 2025-09-21 15:32:08 ::: ::: Using 8 processes to write 8 chunk(s)      
# INFO ::: 2025-09-21 15:32:08 ::: ::: Total entries in all chunks: 1,269
# INFO ::: 2025-09-21 15:32:12 ::: ::: Collecting batches...                 

```

We can now run the `filter` function over the reassigned bam file. What parameters are we using for filteing references? You can find additional information about it in the [filterBAM github repo](https://github.com/genomewalker/bam-filter). 

```bash
# Filtering
filterBAM filter \
    -r /projects/course_3/data/day4/misc/aegenomics.db.len.map \
    -m 5G -t 8 \
    -n 3 -A 92 -a 94 -l 30 --min-normalized-gini 0.4 -e 0.6 \
    --bam results/filterbam/PRI-TJPGK-CATN-112-114.reassigned.bam \
    --stats results/filterbam/PRI-TJPGK-CATN-112-114.stats-all.tsv.gz \
    --stats-filtered results/filterbam/PRI-TJPGK-CATN-112-114.stats-filtered.tsv.gz \
    --bam-filtered results/filterbam/PRI-TJPGK-CATN-112-114.filtered.bam

samtools sort -n -@ 5 -m 8G -o results/filterbam/PRI-TJPGK-CATN-112-114.filtered.n.bam" results/filterbam/PRI-TJPGK-CATN-112-114.filtered.bam"
```

The `-r` specifies where we can find the non-concatenated length of the references for the abundance estimation. With `-A` we will only keep those reads with at least 92% ANI and `-a`  will keep those references with at least 94% of average ANI. The `-n` will keep only those references with at least 3 reads mapping. Additionally, we will only keep references with normalized Gini < 0.4 and references with entropy > 0.6. 

Is there a quick way of checking how many references have we filtered out?

After filtering, we sort the filtered BAM file by name using `samtools` so it can be used by metaDMG.



Finally, we can run the LCA function which will give us not only the number of read across the tree, but also the estimated TAD80 abundance.

```bash
# LCA
filterBAM lca \
    -r /projects/course_3/data/day4/misc/aegenomics.db.len.map \
    -m 5G -t 8 \
    --names /projects/course_3/data/day4/taxonomy/names.dmp \
    --nodes /projects/course_3/data/day4/taxonomy/nodes.dmp \
    --acc2taxid /projects/course_3/data/day4/taxonomy/acc2taxid.map.gz \
    --bam results/filterbam/PRI-TJPGK-CATN-112-114.filtered.bam" \
    --lca-summary results/filterbam/PRI-TJPGK-CATN-112-114.lca-summary.tsv.gz \
    --lca-rank genus \
    --stats results/filterbam/PRI-TJPGK-CATN-112-114.stats-filtered.tsv.gz

```




## Step 4: Damage


No that we have our set of refined references, is time to authenticate them, this means to look for [damage](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3685887/) patterns. 


The metaDMG steps are run with equivalent parameters as for eukaryotes. 

```bash

# LCA
metaDMG-cpp lca \
    --names /projects/course_3/data/day4/taxonomy/names.dmp \
    --nodes /projects/course_3/data/day4/taxonomy/nodes.dmp \
    --acc2tax /projects/course_3/data/day4/taxonomy/acc2taxid.map.gz \
    --sim_score_low 0.90 --sim_score_high 1.0 --how_many 30 --weight_type 1 --fix_ncbi 0 --threads 6 \
    --bam results/filterbam/PRI-TJPGK-CATN-112-114.filtered.n.bam --out_prefix results/metadmg/PRI-TJPGK-CATN-112-114

# Rename output to avoid overwrite files
mv results/metadmg/PRI-TJPGK-CATN-112-114.stat.gz results/metadmg/PRI-TJPGK-CATN-112-114.lca.stat.gz

# DFIT
metaDMG-cpp dfit results/metadmg/PRI-TJPGK-CATN-112-114.bdamage.gz \
    --threads 6 \
    --names /projects/course_3/data/day4/taxonomy/names.dmp \
    --showfits 2 --nopt 10 --nbootstrap 20 --doboot 1 --seed 1234 --lib ds \
    --out results/metadmg/PRI-TJPGK-CATN-112-114

# AGGREGATE
metaDMG-cpp aggregate \
    results/metadmg/PRI-TJPGK-CATN-112-114.bdamage.gz \
    --nodes /projects/course_3/data/day4/taxonomy/nodes.dmp \
    --names /projects/course_3/data/day4/taxonomy/names.dmp \
    --lcastat results/metadmg/PRI-TJPGK-CATN-112-114.lca.stat.gz \
    --out results/metadmg/PRI-TJPGK-CATN-112-114

```

Now that the samples processing is over, we can merge all individual (per sample) outputs into combined tables which we will load into R for its further analysis. Here we have two options:

If we've been able to process all samples we can just merge the individual outputs of both filterBAM and metaDMG into a few combined files including: mapping statistics (filterBAM), LCA statistics [TAD80] (filterBAM), Damage estimates (metaDMG)
LCA (metaDMG)



```bash
# Unify filterBAM output
cd results/filterbam

# filterBam filter stats-all
for file in  *.stats-all.tsv.gz ;  do echo "$file"; zcat "$file" | tail -n +2 | awk -v filename="$file" '{print filename "\t" $0}' >> bam-filter_stats-all.tmp ;  done
zcat *.stats-all.tsv.gz | head -1 | sed 's/^/sample\t/' > bam-filter_header.tsv
cat bam-filter_header.tsv bam-filter_stats-all.tmp > bam-filter_stats-all.tsv
rm bam-filter_header.tsv bam-filter_stats-all.tmp

# filterBam filter stats-filtered
for file in  *.stats-filtered.tsv.gz ;  do echo "$file"; zcat "$file" | tail -n +2 | awk -v filename="$file" '{print filename "\t" $0}' >> bam-filter_stats-filtered.tmp ;  done
zcat *.stats-filtered.tsv.gz | head -1 | sed 's/^/sample\t/' > bam-filter_header.tsv
cat bam-filter_header.tsv bam-filter_stats-filtered.tmp > bam-filter_stats-filtered.tsv
rm bam-filter_header.tsv bam-filter_stats-filtered.tmp

# filterBam lca stats
for file in  *.lca-summary.tsv.gz ;  do echo "$file"; zcat "$file" | tail -n +2 | awk -v filename="$file" '{print filename "\t" $0}' >> bam-filter_lca.tmp ;  done
zcat *.lca-summary.tsv.gz | head -1 | sed 's/^/sample\t/' > bam-filter_header.tsv
cat bam-filter_header.tsv bam-filter_lca.tmp > bam-filter_lca.tsv
rm bam-filter_header.tsv bam-filter_lca.tmp

cd ..


# Unify metaDMG output
cd results/metadmg

# metaDMG dfit
for file in *.dfit.gz ;  do echo "$file"; zcat "$file" | tail -n +2| awk -v filename="$file" '{print filename "\t" $0}' >> metadmg_data2.tsv ; done
zcat *.dfit.gz | head -1 | sed 's/^/sample\t/' > metadmg_header.tsv
cat metadmg_header.tsv metadmg_data2.tsv > tp-metadmg.tsv
rm metadmg_header.tsv metadmg_data2.tsv

# metaDMG lca
for file in  *.lca.stat.gz ;  do echo "$file"; zcat "$file" | tail -n +2| awk -v filename="$file" '{print filename "\t" $0}' >> metadmg_data2.tsv ; done
zcat *.lca.stat.gz | head -1 | sed 's/^/sample\t/' > metadmg_header.tsv
cat metadmg_header.tsv metadmg_data2.tsv > lca-metadmg.tsv
rm metadmg_header.tsv metadmg_data2.tsv
```

If processing all samples has not been possible, we can copy the files that have been previously generated using the exact same code you just ran:

```bash
cp /projects/course_3/data/day4/2025/results/filterbam/bam-filter_* .

cp /projects/course_3/data/day4/2025/results/metadmg/tp-metadmg.tsv .
cp /projects/course_3/data/day4/2025/results/metadmg/lca-metadmg.tsv .
```


## Step 5: post-processing and data visualization 

Now we can download all the necessary files to continue the analysis locally in R, preferably using a visual interface such as RStudio or VS Code. This is what we'll need:

```bash
# 1) filterBAM results
# 2) metaDMG results
# 3) metadata, to be found in: /projects/course_3/data/day4/2025/metadata.tsv
# 4) Tax file, to be found in: /projects/course_3/data/day4/misc/aegenomics.tax.tsv
# 5) Rscripts, to be found in: /projects/course_3/data/day4/2025/Rscripts/*
```

R scripts are organized as:

`01_post_processing`: Preliminary data exploration. Combine taxonomic profiling with damage estimates. Damage authentication. 

`02_alpha_and_betadiversity.R`: Data handling, normalizations, richness and diversity estimations, NMDS ordinations.

`03_functional.R`: Reference-based functional profiling.

