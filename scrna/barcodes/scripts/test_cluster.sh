#!/usr/bin/env bash

distances=(1 2 3 4 5 6 7 8)
ratios=(2 3 4 5 6 7 8)
file_dir="data/cluster"
mkdir -p $file_dir 
mkdir -p $file_dir/centroids
input_file="$file_dir/lineages.txt"
# out_file="$file_dir/ratio_v_distance.csv"


for ratio in "${ratios[@]}"; do
  echo "ratio: $ratio ---------------------"
  for dist in "${distances[@]}"; do
    echo "distance: $dist" 
    starcode -i $input_file -d $dist -r $ratio -q > $file_dir/centroids/star.$ratio.$dist.tsv
  done
done

