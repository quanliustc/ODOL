#!/bin/bash


sample=$1
workdir=$2
fastq_dir=$2

cd  $fastq_dir

module load xenome;
xenome classify  -T 8 -P /cluster/tools/data/genomes/xenome/idx-hg19-mm10  --pairs --host-name $workdir/xenome/mouse.$sample --graft-name  $workdir/xenome/human.$sample -i   $fastq_dir/${sample}_R1_001.fastq.gz  -i  $fastq_dir/${sample}_R2_001.fastq.gz

