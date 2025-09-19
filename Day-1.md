# Small data exercise 
Exercise 1 and 2 are found in slides.

The main conclusion from day one exercise is the large group exercise at the bottom of this page (starting at Exercise 8). This, however, takes too long to run in a classroom setting. Therefore, all exercises prior to the group exercise are based on two very small (simulated) test files that mimic the characteristics of modern and ancient DNA.

Solution or example commands can be found here:
https://docs.google.com/document/d/1OcXQVS-ZC_86BIoVgEWlEC0Tgnwu1gW7kKrADj7Y2Mo/edit?usp=sharing

The sequencing files you will need to map are single-end NGS data two different pathogens.

In this part you are given two compressed FASTQ files in the directory course/data/day1

One of these files is ancient, and one is modern. They are both reads from the pathogen <i>Pseudomonas aeruginosa</i> (reference genome fasta: paeruginosa.fasta.gz)

~~~bash
inspector.fastq.gz
barnaby.fastq.gz 
~~~

The goal is to ascertain which of the files (Inspector or Barnaby) belongs to the modern or ancient sample. For this exercise, you can look at the computer exercises from part1 and part2 for inspirations 

## Exercise 3:

1. Find the data folder and copy it to your directory
 ```bash
 cp -r ~/course/data/day1/* .
 ```

2. What is in the folder?
```bash
ls ~/course/data/day1/* .
```

3. What are the sizes of the files in the folder?
```bash
du -sk ~/course/data/day1/*
```

4. Validate that you have copied the data to your folder

```bash
pwd
ls -l
```

## Exercise 4:

Note that for the following exercises the commands are examples, you will need to change the file names to suit your FASTQs, and run each command twice (one for each file). 

1. Figure out how many lines and how many reads the FASTQ files contain
```bash
zcat file.fastq.gz | wc -l
```

```bash
zcat file.fastq.gz | awk '{s++}END{print s/4}'
```
 
2. Perform, using fastp, adapter trimming on the provided sample sequence files. Make sure to discard reads under 30 bp (-l parameter).
```bash
fastp -i file.fastq.gz -o file.trimmed.fastq -l 30
```

3. What are the output files?
```bash
ls . 
``` 

4. How many reads do the trimmed files contain?
```bash
cat file.trimmed.fastq|awk '{s++}END{print s/4}'
```

5. What adapter sequences were detected? (look at the fastp output)

6. How many reads did not pass the filter, and why? (fastp output)

7. What is the average read length of the trimmed files?
```bash
cat file.trimmed.fastq | awk 'NR%4==2{sum+=length($0)}END{print sum/(NR/4)}'
``` 

a. as loop

```bash
for i in *.gz
do
echo ${i}
zcat ${i} | awk '{s++}END{print s/4}'
done
```

## Exercise 5 
1. Let us start by indexing the fasta

```bash
bowtie2-build reference.fasta.gz bw2index
```
What files are generated?

2. Start to map the data
```bash
bowtie2 -x bw2index -U file.trimmed.gz -S output.sam
``` 


```bash
##or step1 and step2 if we are using bwa
bwa index reference.fasta.gz
bwa aln -t 5 reference.fasta.gz file.trimmed.fastq > file.trimmed.sai 
bwa samse reference.fasta.gz file.trimmed.sai file.trimmed.fastq > file.trimmed.sam
``` 

 
3. Convert the sam files to bam
```bash
samtools view file.trimmed.sam -b > file.trimmed.bam
```

4. Which files are bigger, the sam files or the bam files?
```bash
ls -l .
``` 

5. Visually inspect the first 10 reads of a bam file
```bash
samtools view file.trimmed.bam | head
```

6. Sort the bam files
 ```bash
 samtools sort file.trimmed.bam -o file.trimmed.sorted.bam
 ```

7. How many reads do the bam files contain?
 ```bash
 samtools view -c file.trimmed.sorted.bam
 ```
 
 
## Exercise 6 

1. How many unmapped reads are there in both bams? 
 ```bash
 samtools flagstat file.trimmed.sorted.bam
 ```

2. Remove unmapped reads and reads with mapping quality less than 30
 ```bash
 samtools view -b -F4 -q 30 file.trimmed.sorted.bam > file.filtered.bam
 ```

3. How many reads were removed during filtering? (Compare output of exercise 6.1 and below command)
 ```bash
 samtools view -c file.filtered.bam
 ```

4. Remove duplicate reads
 ```bash
 samtools rmdup -s file.filtered.bam file.filtered.rmdup.bam
 ```

5. How many reads were duplicates?
 ```bash
 samtools view -c file.filtered.rmdup.bam 
 ```

6. Get the average length of the remaining reads
 ``` 
 samtools view file.filtered.rmdup.bam | awk '{print length($10)}' | datamash mean 1 
 ```

## Exercise 7

1. Index the bam files
 ```bash
 samtools index file.filtered.rmdup.bam
 ```

2. Run mapDamage
 ```bash
 mapDamage -i file.filtered.rmdup.bam -r paeruginosa.fasta.gz --no-stats
 ```

3. Look at the plots 

# Competitive mapping, quality controlled reads. (The Holi pipeline setp-by-step) 
Go to your working directory (wdir) and make a new folder called mapping

```
cd /projects/course_3/scratch/<KUID>
mkdir day1
cd day1
```
Make a symbolic link to one of the fastq files

```
ln -s /projects/course_3/data/day1/fastq/PRI-TJPGK-CATN-26-28.fq.gz .
ls -lh
```
(hint, to unlink it do `unlink PRI-TJPGK-CATN-26-28.fq.gz`)

Let's check how the file looks to verify that it is a fastq file and that the file in fact have been trimmed. 

```
zcat PRI-TJPGK-CATN-26-28.fq.gz | head -40
```
This prints the first 40 lines of the file to stdout. You might notice that all sequences are identical length. This is because the data has not been trimmed for adapter sequences.

## let's trim the adaptors
We first load the module (programme) we need
``` 
module load fastp
```
Then lets call for the help page to find the usage information
```
fastp --help
```

Can you find the options in the page, what are the options doing? 
```
srun -A teaching --reservation=aeGenomics2025 --cpus-per-task=2 --mem=10G --time=00:15:00 fastp -i PRI-TJPGK-CATN-26-28.fq.gz -o PRI-TJPGK-CATN-26-28.trim.fq.gz -D --dup_calc_accuracy 5 -g -x -q 30 -e 25 -l 30 -y -p -h {}.fastp.report.html -w 2
```

## remove of duplicates using [vsearch](https://github.com/torognes/vsearch) and filter sequences shorter than 30Bp
```
vsearch --help
```
After viewing the options try and run the test.fq
```
vsearch --fastx_uniques PRI-TJPGK-CATN-26-28.fq.gz --fastqout PRI-TJPGK-CATN-26-28.vs.fq --minseqlength 30 --strand both
```
and we zip the file to compress the size. It is always good practice to compress your files when possible.
```
gzip PRI-TJPGK-CATN-26-28.vs.fq
```
We can now check that the read count has changed in the files by simply counting the lines in each file

```
zcat PRI-TJPGK-CATN-26-28.vs.fq.gz | wc -l
zcat PRI-TJPGK-CATN-26-28.fq.gz | wc -l
```

## Read length distribution of the raw data how does it look.
```
zcat PRI-TJPGK-CATN-26-28.vs.fq.gz | awk '{if(NR%4==2) print length($1)}' | sort -n | uniq -c > PRI-TJPGK-CATN-26-28.vs.fq.gz.read_length.txt
```
Now view this file in the terminal using more or cat or a text editor.

You can also use the command below to view the distribution more graphically by copy and pasting the following command.

```
awk '
{ c[$2]=$1; if ($1>max) max=$1 }                 # c[length]=count
END {
  for (l=30; l<=151; l++) if (l in c) {
    n = int((c[l]/max)*60)                        # scale to 60 chars wide
    printf "%4d | ", l
    for (i=0;i<n;i++) printf "#"
    printf " %d\n", c[l]
  }
}' PRI-TJPGK-CATN-26-28.vs.fq.gz.read_length.txt
```

## Mapping of reads to a custom database

Align your quality-checked reads (refer to this repository for suggested quality controls before alignment) against the database, an example:
Bowtie2 (https://bowtie-bio.sourceforge.net/bowtie2/manual.shtml) and BWA (https://bio-bwa.sourceforge.net/bwa.shtml) are popular alignment tools used in bioinformatics to map short DNA sequences (reads) to a reference genome. Both Bowtie2 and BWA are alignment tools used to map short DNA reads to a reference genome. Bowtie2 is favoured for its speed and memory efficiency, while BWA is known for its versatility and accuracy, with different modes optimized for various read types and use cases. The choice between them depends on the specific requirements of your sequencing project.

There are alternatives to the alignment tools, where the k-mer-based metagenomic classification tools: Kraken2, Kraken-Uniq, and Kaiju, are probably the most used examples. While the k-mer matching approach is good for rapidly assigning taxonomic labels to DNA sequences. it suffers from accuracy and is often limited to taxonomic classification only.

In this tutorial, we will dig into the bowtie2 aligner and how to use it combined with downstream tools to not only taxonomically classify reads

The database is perhaps one of the most important driving factors in specificity (accuracy) and sensitivity (in faster modes reads might not match) of your analysis, besides the settings during the mapping. However, there should be a balance between speed, sensitivity and specificity. 

Given that ancient environmental DNA often involves short (100-50 Bp) to ultra-short (50-30Bp) DNA molecules, it is recommended to use end-to-end alignments, which are the default setting in the bowtie2 options. Why we have preferred bowtie2 over bwa, is explained by the fact that bowtie2 offers crucial options that for example allow us to parse multiple alignments to different references by one read which bwa does not. This is important as conserved regions across different species can recruit identical reads and hence by default settings in both mappers will get a low mapping quality. Now this would often be filtered in normal ancient DNA pipelines, however, these conserved regions can still have taxonomical value. 

### The database is perhaps one of the most important driving factors in specificity (accuracy) and sensitivity (in faster modes reads might not match) of your analysis, besides the settings during the mapping. there is a balance between speed, sensitivity and specificity.  

### Choose your groups working dir for the assignment
cd ~/projects/course_3/scratch/<groupX> 

### Link the 6 FASTQ files provided for Prof. Brown’s samples
ln -s ~/projects/course_3/data/day1/fastq/*fq.gz .

### Make a clean sample list (one basename per line, no extensions)
for f in *.fq.gz; do basename "${f%.fq.gz}"; done | sort -u > sample.list
wc -l sample.list   # should be 6


Let's first test that the command runs

```
module load bowtie2 samtools   
srun -A teaching --reservation=aeGenomics2025 --cpus-per-task=5 --mem=50G --time=00:15:00 bowtie2 --threads 5 -k 100 -x ~/projects/course_3/data/day1/db/aegenomics.db3 -U fastq/PRI-TJPGK-CATN-26-28.vs.fq.gz --no-unal | samtools view -bS - > PRI-TJPGK-CATN-26-28.bam
```

It should now print something like this to stdout

3906012 reads; of these:
  3906012 (100.00%) were unpaired; of these:
    11682 (0.30%) aligned 0 times
    1138334 (29.14%) aligned exactly 1 time
    2755996 (70.56%) aligned >1 times
99.70% overall alignment rate

If so, then you are ready to find your group members and continue with the group assignment. Please also, but please start with reflecting what these statistics mean and about the overall alignment rate. Hint, would it be natural to have almost 100% of the reads aligned from a metagenome? 

# Group assignment 

In the GitHub classroom, there is an assignment that finalises this day-1 course.

## Mapping your data

Now with the knowledge you have obtained in today's exercises please pair up in your groups and begin by
1. draw an outline of a workflow for each step in which you plan to process the 6 samples from Prof. Brown. 
1a. make a symbolic link to the remaining files using the command below
```
ln -s ~/course/data/shared/fastq/*fq.gz ~/course/wdir/mapping/
```
2. for each step discuss with your group members which parameters to set and write down the arguments for selecting these. 
3. next make first a loop that removes duplicated sequences in your files
4. then make a loop that one by one will loop over each dereplicated file and map each read to the provided database using --threads 5. 
5. write all commands in your GitHub repo by accepting the classroom assignment, with comments explaining what each step does. And push the changes to finalise the assignment.
6. if time permits you could also add the read length extraction and even a plot perhaps? 


### Mapping and filtering cheat loop!

Lets run a loop deduplicating, mapping and filtering. We will work more in-depth with the filtering tomorrow. 
 
```
tmux mapping_filtering
```
Create a list of all samples
```
ll *fq.gz | awk '{print $9}' | cut -f1 -d. > sample.list
```
Run all samples through the vsearch, bowtie2 and bam-filter commands.

```
conda activate env2 
while read -r line 
do 
arr=($line)
sample=${arr[0]}
vsearch --fastx_uniques $sample.fq.gz --fastqout $sample.vs.fq --minseqlength 30 --strand both
bowtie2 --threads 5 -k 100 -x ~/course/data/day1/db/aegenomics.db3 -U $sample.vs.fq --no-unal | samtools view -bS - > $sample.bam 2> $sample.bam.log
filterBAM filter -m 8G -t 5 -n 3 -A 92 -a 95 -N --bam $sample.bam --stats $sample.stats.tsv.gz --stats-filtered $sample.stats-filtered.tsv.gz --bam-filtered $sample.filtered.bam --include-low-detection &> $sample.bam-filter.log
done < sample.list
```

#### Basic tmux Commands

Start a new tmux session
```
tmux
```
Start a new session with a specific name:
```
tmux new -s <session-name>
```
List tmux sessions
```
tmux ls
```
Attach to an existing session
```
tmux attach -t <session-name>
```
Detach from a session
Inside tmux, press:
```
Ctrl + b, d
```


