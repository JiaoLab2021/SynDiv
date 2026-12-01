#!/usr/bin/env python3

import argparse
import logging
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.realpath(__file__)), "src"))
from syndiv_pipeline.common import (CODE_DIR, LogFormatter, log_header, log_resources, log_stage, logger, make_dir, read_config,
                                    read_metadata, run_cmd, write_fasta_lengths)
try:
    from syndiv_pipeline.no_syn_alignment import align_no_syn
except ImportError as error:  # pandas or numpy
    sys.exit(f"SynDiv: cannot import pandas and numpy ({error}); install them (conda install pandas numpy) or activate the SynDiv environment.")

SYNDIV_C = os.path.join(CODE_DIR, "SynDiv_c")


def parse_args(metadata):
    """Parse the command line, check the numeric options and make the input paths absolute."""
    parser = argparse.ArgumentParser(
        description=f"{metadata['name']}: {metadata['description']}\n"
                    f"Runs multiinter, coor, no_syn, no_syn_alignment, cal and window in one go.\n\n"
                    f"Version: {metadata['version']}\n"
                    f"Date: {metadata['build_date']}\n"
                    f"Author: {metadata['author']}\n"
                    f"Contact: {metadata['email']}",
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--version", action="version", version=metadata["version"])
    input_option = parser.add_argument_group(title="Input Files")
    input_option.add_argument("-r", "--reference", dest="reference", metavar="FILE", help="reference FASTA", type=str, required=True)
    input_option.add_argument("-c", "--config", dest="config", metavar="FILE", help="config file: sample, genome, aligns and syri.out per line (tab-separated)", type=str, required=True)
    alignment_option = parser.add_argument_group(title="Alignment arguments")
    alignment_option.add_argument("-F", dest="ftype", help=argparse.SUPPRESS, default="S", choices=["T", "S", "B", "P"])
    alignment_option.add_argument("-f", dest="f", help=argparse.SUPPRESS, default=True, action="store_false")
    alignment_option.add_argument("--no-chrmatch", dest="chrmatch", help=argparse.SUPPRESS, default=False, action="store_true")
    alignment_option.add_argument("--synRatio", dest="synRatio", metavar="FLOAT", help="min aligned fraction to take a sample pair as syntenic; lower is faster [%(default)s]", type=float, default=0.8)
    alignment_option.add_argument("--nosynRatio", dest="nosynRatio", metavar="FLOAT", help="max aligned fraction to take a sample pair as non-syntenic; higher is faster [%(default)s]", type=float, default=0.05)
    cal_option = parser.add_argument_group(title="SynDiv_c cal arguments")
    cal_option.add_argument("--mode", dest="mode", metavar="STR", help="normal, or fast (uses more memory) [%(default)s]", default="normal", choices=["fast", "normal"])
    cal_option.add_argument("--buffer", dest="buffer", metavar="INT", help="read buffer per input file in MB [%(default)s]", type=int, default=1)
    window_option = parser.add_argument_group(title="SynDiv_c window arguments")
    window_option.add_argument("--window", dest="window", metavar="INT", help="window size in bp [%(default)s]", type=int, default=5000)
    window_option.add_argument("--step", dest="step", metavar="INT", help="step size in bp [%(default)s]", type=int, default=1000)
    parallel_option = parser.add_argument_group(title="parallel")
    parallel_option.add_argument("--jobs", dest="jobs", metavar="INT", help="alignment jobs run in parallel [%(default)s]", type=int, default=30)
    parallel_option.add_argument("--threads", dest="threads", metavar="INT", help="threads used by SynDiv_c [%(default)s]", type=int, default=10)
    other_option = parser.add_argument_group(title="Additional arguments")
    other_option.add_argument("--dir", dest="dir", metavar="DIR", help="working directory [current directory]", action="store")
    other_option.add_argument("--prefix", dest="prefix", metavar="STR", help="prefix of the output file names [%(default)s]", type=str, default="SynDiv")
    other_option.add_argument("--debug", dest="debug", help="one job and one thread, keep the temporary files and print debug messages", default=False, action="store_true")
    args = parser.parse_args()
    for option, value in (("--threads", args.threads), ("--jobs", args.jobs), ("--buffer", args.buffer), ("--window", args.window), ("--step", args.step)):
        if value < 1:
            parser.error(f"{option} {value}: must be at least 1.")
    for option, value in (("--synRatio", args.synRatio), ("--nosynRatio", args.nosynRatio)):
        if not 0 <= value <= 1:
            parser.error(f"{option} {value}: must be between 0 and 1.")
    args.reference = os.path.abspath(args.reference)
    args.config = os.path.abspath(args.config)
    args.dir = os.path.abspath(args.dir) if args.dir else os.getcwd()
    if args.debug:
        args.jobs = 1
        args.threads = 1
    return args


def read_samples(config):
    """Read the four-column config into {sample: {genome, aligns, syri}} (paths absolute); raise on a repeated, reserved ('reference') or '_'-containing sample name or a missing or empty file."""
    samples = {}
    for sample, genome, aligns, syri in read_config(config, 4):
        if sample in samples:
            raise ValueError(f"'{config}': sample '{sample}' is listed twice.")
        if sample == "reference":
            raise ValueError(f"'{config}': the sample name 'reference' is reserved for the reference genome; please rename it.")
        if "_" in sample:
            raise ValueError(f"Sample name '{sample}' contains '_'; please remove it.")
        samples[sample] = {"genome": os.path.abspath(genome), "aligns": os.path.abspath(aligns), "syri": os.path.abspath(syri)}
        for path in samples[sample].values():
            if not (os.path.isfile(path) and os.path.getsize(path) > 0):
                raise ValueError(f"'{path}': file does not exist or is empty.")
    logger.info(f"  - Samples: {len(samples):,}")
    return samples


def run_multiinter(args, samples):
    """Run 'SynDiv_c multiinter' in <dir>/multiinter; return its output file."""
    stage_dir = make_dir(os.path.join(args.dir, "multiinter"))
    out = os.path.join(stage_dir, f"{args.prefix}.multiinter.out")
    syri_files = " ".join(sample["syri"] for sample in samples.values())
    run_cmd(f"{SYNDIV_C} multiinter -i {syri_files} -n {' '.join(samples)} -o {out}",
            log=os.path.join(stage_dir, f"{args.prefix}.multiinter.log"))
    return out


def run_coor(args, samples, multiinter_file):
    """Run 'SynDiv_c coor' in <dir>/coor; return its output file."""
    stage_dir = make_dir(os.path.join(args.dir, "coor"))
    out = os.path.join(stage_dir, f"{args.prefix}.coor.out")
    aligns_files = " ".join(sample["aligns"] for sample in samples.values())
    run_cmd(f"{SYNDIV_C} coor -s {multiinter_file} -t {args.threads} -i {aligns_files} -n {' '.join(samples)} -o {out}",
            log=os.path.join(stage_dir, f"{args.prefix}.coor.log"))
    return out


def run_no_syn(args, samples, coor_file):
    """Write the chromosome lengths of each genome and run 'SynDiv_c no_syn' in <dir>/no_syn; return its output file."""
    stage_dir = make_dir(os.path.join(args.dir, "no_syn"))
    length_files = [os.path.join(stage_dir, f"{name}.length") for name in samples]
    for sample, length_file in zip(samples.values(), length_files):
        write_fasta_lengths(sample["genome"], length_file)
    out = os.path.join(stage_dir, f"{args.prefix}.no_syn.out")
    run_cmd(f"{SYNDIV_C} no_syn --coor {coor_file} --lengths {' '.join(length_files)} -n {' '.join(samples)} -o {out}",
            log=os.path.join(stage_dir, f"{args.prefix}.no_syn.log"))
    return out


def run_cal(args, samples, coor_file, no_syn_file, no_syn_alignment_file):
    """Run 'SynDiv_c cal' in <dir>/cal (with --fast in fast mode); return its output file."""
    stage_dir = make_dir(os.path.join(args.dir, "cal"))
    out = os.path.join(stage_dir, f"{args.prefix}.cal.out")
    aligns_files = " ".join(sample["aligns"] for sample in samples.values())
    fast = "--fast " if args.mode == "fast" else ""
    run_cmd(f"{SYNDIV_C} cal -t {args.threads} -r {args.reference} --coor {coor_file} --no_syn {no_syn_file} "
            f"--syri_outs {no_syn_alignment_file} --buffer {args.buffer} {fast}--aligns {aligns_files} -n {' '.join(samples)} -o {out}",
            log=os.path.join(stage_dir, f"{args.prefix}.cal.log"))
    return out


def run_window(args, cal_file):
    """Run 'SynDiv_c window' with its output in <dir>; return the output file."""
    out = os.path.join(args.dir, f"{args.prefix}.win.out")
    run_cmd(f"{SYNDIV_C} window -r {args.reference} -i {cal_file} -w {args.window} -s {args.step} -o {out}",
            log=os.path.join(args.dir, f"{args.prefix}.window.log"))
    return out


def main():
    """Run the SynDiv pipeline: multiinter, coor, no_syn, no_syn_alignment, cal and window."""
    metadata = read_metadata()
    args = parse_args(metadata)
    handler = logging.StreamHandler()
    handler.setFormatter(LogFormatter())
    logger.addHandler(handler)
    logger.setLevel(logging.DEBUG if args.debug else logging.INFO)
    log_header(metadata)
    try:
        for path in (args.reference, args.config):
            if not os.path.exists(path):
                raise RuntimeError(f"'{path}': no such file or directory.")
        os.makedirs(args.dir, exist_ok=True)

        log_stage("Reading the configuration file ...")
        samples = read_samples(args.config)

        log_stage("Finding the syntenic intervals shared by the samples ...")
        multiinter_file = run_multiinter(args, samples)

        log_stage("Finding the query coordinates of the shared syntenic intervals ...")
        coor_file = run_coor(args, samples, multiinter_file)

        log_stage("Finding the non-syntenic regions of the query genomes ...")
        no_syn_file = run_no_syn(args, samples, coor_file)

        log_stage("Aligning the non-syntenic regions of sample pairs ...")
        genomes = {name: sample["genome"] for name, sample in samples.items()}
        no_syn_alignment_file = align_no_syn(args, genomes, no_syn_file, os.path.join(args.dir, "no_syn_alignment"))

        log_stage("Computing the syntenic diversity of each reference position ...")
        cal_file = run_cal(args, samples, coor_file, no_syn_file, no_syn_alignment_file)

        log_stage("Averaging the syntenic diversity in sliding windows ...")
        window_file = run_window(args, cal_file)

        log_stage("Results ...")
        logger.info(f"  - Syntenic diversity: {cal_file}")
        if os.path.exists(f"{cal_file}.ins"):
            logger.info(f"  - Insertions: {cal_file}.ins")
        logger.info(f"  - Windows: {window_file}")
    except KeyboardInterrupt:
        logger.error("Interrupted.")
        sys.exit(130)
    except Exception as error:
        message = str(error) if isinstance(error, (RuntimeError, ValueError)) else f"{type(error).__name__}: {error}"
        for line in message.split("\n"):
            logger.error(line)
        sys.exit(1)
    log_resources()


if __name__ == "__main__":
    main()
