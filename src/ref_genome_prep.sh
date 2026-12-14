#!/bin/env bash
# author: ph-u
# script: ref_genome_prep.sh
# desc: download genome from ENA downloader and format genome length data
# in: bash ref_genome_prep.sh [../custom/loc/input.csv] [haploid|diploid]
# out: data/<accession>.gff, from the 'ref genome <cell>' line of input.csv (accession up to its first '.'),
#      e.g. data/GCA_000014365.gff; func.r finds it by that accession. The diploid (yeast) GFF is already in raw/
#      and the image: a second copy in data/ makes func.r stop (two GFFs match)
# arg: 2 (optional; defaults ../raw/input.csv haploid)
# date: 20260622, 20261214

[ -z $1 ] && inFile="../raw/input.csv" || inFile=$1
cEll=${2:-haploid}

aCc=`grep "^ref genome ${cEll}," ${inFile} | head -n 1 | cut -f 2 -d "," | cut -f 1 -d "."`
[ -z "${aCc}" ] && echo "no 'ref genome ${cEll}' line in ${inFile}" && exit 1

##### Genome Download #####

mkdir -p ../data

#java -jar ena-file-downloader.jar --accessions=${aCc} --format=READS_FASTQ --location=../data/ --protocol=FTP --asperaLocation=null # https://github.com/natesheehan/rena/tree/main/inst/extdata/ena-file-downloader

[ -d ../data/ref ] && rm -r ../data/ref/

datasets download genome accession ${aCc} --dehydrated --filename ref.zip --include gff3 && unzip ref.zip -d ../data/ref && datasets rehydrate --directory ../data/ref/

##### Gene annotation file extraction #####

rEf=`find ../data/ref/ | grep -e ".gff$"`
echo -e "${rEf}"
mv ${rEf} ../data/${aCc}.gff

rm ref.zip
rm -r ../data/ref

exit
