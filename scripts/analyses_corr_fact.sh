#!/bin/bash

hosts=("kitt" "hal" "cnaf")

if [ "$#" -lt 4 ]; then
  echo "Usage: $0 <host> <hypothesis> <num_of_files> <step> [<min_clu_ene>] [<save_root_file>]"
  exit 1
fi

if [[ ! " ${hosts[@]} " =~ " $1 " ]]; then
  echo "Unknown host: $1"
  exit 1
fi

if [ $2 == "THREE_PI0" ]; then
  echo "Running three_pi0_control_sample.cpp"
  if [ "$#" -lt 5 ]; then
    echo "Usage: $0 <host> <hypothesis> <num_of_files> <step> <min_clu_ene> [<save_root_file>]"
    exit 1
  fi

  save_root=${6:-false}
  nohup root -l -b -q 'three_pi0_control_sample.cpp+("'"$1"'", "'"$2"'", '$3', '$4', '$5', '"$save_root"')' > logs/three_pi0_control_sample_step_${4}.log 2>&1 &

elif [ $2 == "SEMILEPTONIC" ]; then
  echo "Running semileptonic_control_sample.cpp"
  if [ "$#" -lt 4 ]; then
    echo "Usage: $0 <host> <hypothesis> <num_of_files> <step> [<save_root_file>]"
    exit 1
  fi

  save_root=${5:-false}
  nohup root -l -b -q 'semileptonic_control_sample.cpp+("'"$1"'", "'"$2"'", '$3', '$4', '"$save_root"')' > logs/semileptonic_control_sample_step_${4}.log 2>&1 &

elif [ $2 == "FOUR_PI" ]; then
  echo "Running doublepi_control_sample.cpp"
  if [ "$#" -lt 5 ]; then
    echo "Usage: $0 <host> <hypothesis> <num_of_files> <step> <min_clu_ene> [<save_root_file>]"
    exit 1
  fi

  min_clu_ene=$5
  save_root=${6:-false}
  nohup root -l -b -q 'doublepi_control_sample.cpp+("'"$1"'", "'"$2"'", '$3', '$4', '$min_clu_ene', '"$save_root"')' > logs/doublepi_control_sample_step_${4}.log 2>&1 &

else
  echo "Unknown hypothesis: $2"
  exit 1
fi