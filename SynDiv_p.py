#!/usr/bin/env python3

import argparse
import logging
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.realpath(__file__)), "src"))
from syndiv_pipeline.common import LogFormatter, log_header, log_resources, log_stage, logger, read_config, read_metadata
try:
    from syndiv_pipeline.no_syn_alignment import align_no_syn
except ImportError as error:  # pandas or numpy
    sys.exit(f"SynDiv_p: cannot import pandas and numpy ({error}); install them (conda install pandas numpy) or activate the SynDiv environment.")


def parse_args(metadata):
    """Parse the command line, check the numeric options and make the input paths absolute."""
    parser = argparse.ArgumentParser(
        description=f"{metadata['name']}: {metadata['description']}\n"
                    f"Runs the no_syn_alignment step: aligns the non-syntenic regions of sample pairs.\n\n"
                    f"Version: {metadata['version']}\n"
                    f"Date: {metadata['build_date']}\n"
                    f"Author: {metadata['author']}\n"
                    f"Contact: {metadata['email']}",
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--version", action="version", version=metadata["version"])
    input_option = parser.add_argument_group(title="Input Files")
    input_option.add_argument("-i", "--input", dest="input", metavar="FILE", help="non-syntenic coordinates, output of 'SynDiv_c no_syn'", type=str, required=True)
    input_option.add_argument("-c", "--config", dest="config", metavar="FILE", help="genome config file: sample and genome per line (tab-separated)", type=str, required=True)
    alignment_option = parser.add_argument_group(title="Alignment arguments")
    alignment_option.add_argument("-F", dest="ftype", help=argparse.SUPPRESS, default="S", choices=["T", "S", "B", "P"])
    alignment_option.add_argument("-f", dest="f", help=argparse.SUPPRESS, default=True, action="store_false")
    alignment_option.add_argument("--no-chrmatch", dest="chrmatch", help=argparse.SUPPRESS, default=False, action="store_true")
    alignment_option.add_argument("--synRatio", dest="synRatio", metavar="FLOAT", help="min aligned fraction to take a sample pair as syntenic; lower is faster [%(default)s]", type=float, default=0.8)
    alignment_option.add_argument("--nosynRatio", dest="nosynRatio", metavar="FLOAT", help="max aligned fraction to take a sample pair as non-syntenic; higher is faster [%(default)s]", type=float, default=0.05)
    parallel_option = parser.add_argument_group(title="parallel")
    parallel_option.add_argument("--jobs", dest="jobs", metavar="INT", help="alignment jobs run in parallel [%(default)s]", type=int, default=30)
    parallel_option.add_argument("--threads", dest="threads", metavar="INT", help="not used (kept for compatibility with SynDiv) [%(default)s]", type=int, default=10)
    other_option = parser.add_argument_group(title="Additional arguments")
    other_option.add_argument("--dir", dest="dir", metavar="DIR", help="working directory [current directory]", action="store")
    other_option.add_argument("--prefix", dest="prefix", metavar="STR", help="prefix of the output file names [%(default)s]", type=str, default="SynDiv")
    other_option.add_argument("--debug", dest="debug", help="one job, keep the temporary files and print debug messages", default=False, action="store_true")
    args = parser.parse_args()
    for option, value in (("--threads", args.threads), ("--jobs", args.jobs)):
        if value < 1:
            parser.error(f"{option} {value}: must be at least 1.")
    for option, value in (("--synRatio", args.synRatio), ("--nosynRatio", args.nosynRatio)):
        if not 0 <= value <= 1:
            parser.error(f"{option} {value}: must be between 0 and 1.")
    args.input = os.path.abspath(args.input)
    args.config = os.path.abspath(args.config)
    args.dir = os.path.abspath(args.dir) if args.dir else os.getcwd()
    if args.debug:
        args.jobs = 1
        args.threads = 1
    return args


def read_genomes(config):
    """Read the two-column config into {sample: genome} (paths absolute); raise on a repeated or '_'-containing sample name or a missing or empty genome."""
    genomes = {}
    for sample, genome in read_config(config, 2):
        if sample in genomes:
            raise ValueError(f"'{config}': sample '{sample}' is listed twice.")
        if "_" in sample:
            raise ValueError(f"Sample name '{sample}' contains '_'; please remove it.")
        genomes[sample] = os.path.abspath(genome)
        if not (os.path.isfile(genomes[sample]) and os.path.getsize(genomes[sample]) > 0):
            raise ValueError(f"'{genomes[sample]}': file does not exist or is empty.")
    logger.info(f"  - Samples: {len(genomes):,}")
    return genomes


def main():
    """Align the non-syntenic regions of sample pairs (the no_syn_alignment step of SynDiv)."""
    metadata = read_metadata()
    args = parse_args(metadata)
    handler = logging.StreamHandler()
    handler.setFormatter(LogFormatter())
    logger.addHandler(handler)
    logger.setLevel(logging.DEBUG if args.debug else logging.INFO)
    log_header(metadata)
    try:
        for path in (args.input, args.config):
            if not os.path.exists(path):
                raise RuntimeError(f"'{path}': no such file or directory.")
        os.makedirs(args.dir, exist_ok=True)

        log_stage("Reading the configuration file ...")
        genomes = read_genomes(args.config)

        log_stage("Aligning the non-syntenic regions of sample pairs ...")
        no_syn_alignment_file = align_no_syn(args, genomes, args.input, os.path.join(args.dir, "no_syn_alignment"))

        log_stage("Results ...")
        logger.info(f"  - Syntenic regions of sample pairs: {no_syn_alignment_file}")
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
