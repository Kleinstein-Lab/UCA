import argparse
import subprocess
import os
import sys
import time

def get_base(args):
    # /linearham/work/<subsample_size>/<clone>[/heavy|/light], matching the
    # speed_table/linearham/<sub_size>/<i> folders made by make_files.R
    # (method and sim_type are only used for the log and timing file)
    parts = ["/linearham/work", args.subsample_size, args.clone]
    if args.light:
        parts.append("light")
    elif args.method != "bcr_phylo":
        parts.append("heavy")
    return os.path.join(*parts)

def run_partis(args):
    print("Running Partis on clone: {}, subsample size: {}".format(
        args.clone, args.subsample_size))

    # Set up the partis files and outdirectory 
    base = get_base(args)
    
    fasta_file = os.path.join(base, "all_samples_airr.fasta")
    outdir = os.path.join(base, args.mcmc_iter)

    print("Input FASTA file: {}".format(fasta_file))
    print("Output directory: {}".format(outdir))

    # Check if input file exists
    if not os.path.exists(fasta_file):
        print("ERROR: Input FASTA file does not exist: {}".format(fasta_file))
        exit(1)

    # Determine locus value
    fasta_dir = os.path.dirname(fasta_file)
    locus_file = os.path.join(fasta_dir, "locus.txt")

    if os.path.exists(locus_file):
        try:
            with open(locus_file, 'r') as f:
                locus = f.read().strip().lower()
            
            if locus:
                print("Found locus file: {}, using locus: {}".format(locus_file, locus))
            else:
                print("WARNING: locus file: {}, is empty, defaulting to 'igh'".format(locus_file))
                locus = "igh"
        except Exception as e:
            print("ERROR: Could not read locus file {}: {}".format(locus_file, e))
            print("Defaulting to locus: igh")
            locus = "igh"
    else:
        print("No locus file found at {}, defaulting to locus: igh".format(locus_file))
        locus = "igh"

    # Create output directory if it doesn't exist
    try:
        if not os.path.exists(outdir):
            os.makedirs(outdir)
        print("Created/verified output directory: {}".format(outdir))
    except Exception as e:
        print("ERROR: Could not create output directory {}: {}".format(outdir, e))
        exit(1)

    # Construct the scons command
    scons_command = [
        "scons",
        "--run-partis",
        "--fasta-path={}".format(fasta_file),
        "--locus={}".format(locus),
        "--outdir={}".format(outdir),
        "--all-clonal-seqs"
    ]

    # Run the command
    try:
        p = subprocess.Popen(scons_command, cwd="/linearham", stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        out, err = p.communicate()
        if not isinstance(out, str):
            out = out.decode('utf-8', 'replace')
        if not isinstance(err, str):
            err = err.decode('utf-8', 'replace')
        print("scons stdout:\n" + out + "\n")
        print("scons stderr:\n" + err + "\n")
        sys.stdout.flush()
        if p.returncode != 0:
            raise Exception("scons exited with return code {}".format(p.returncode))
    except Exception as e:
        print("Error running scons: {}\n".format(e))
        sys.stdout.flush()
        exit(1)

def run_linearham(args):
    base = get_base(args)
    print("Running Linearham with clone: {}, subsample size: {}, MCMC iterations: {}".format(
        args.clone, args.subsample_size, args.mcmc_iter))

    partis_yaml_file = os.path.join(base, args.mcmc_iter, "partis_run.yaml")
    if not os.path.exists(partis_yaml_file):
        print("ERROR: Missing partis output yaml: {}".format(partis_yaml_file))
        exit(1)

    parameter_dir = os.path.join(base, args.mcmc_iter, "parameter_dir")
    if not os.path.exists(parameter_dir):
        print("ERROR: Missing parameter directory: {}".format(parameter_dir))
        exit(1)
    outdir = os.path.join(base, args.mcmc_iter)

    scons_command = [
        "scons",
        "--run-linearham",
        "--outdir={}".format(outdir),
        "--partis-yaml-file={}".format(partis_yaml_file),
        "--parameter-dir={}".format(parameter_dir),
        "--mcmc-iter={}".format(args.mcmc_iter)
    ]

    # time only the linearham scons call (not partis, not the file checks)
    start = time.time()
    returncode = None
    try:
        p = subprocess.Popen(scons_command, cwd="/linearham", stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        out, err = p.communicate()
        returncode = p.returncode
        elapsed = time.time() - start
        if not isinstance(out, str):
            out = out.decode('utf-8', 'replace')
        if not isinstance(err, str):
            err = err.decode('utf-8', 'replace')
        print("scons stdout:\n" + out)
        print("scons stderr:\n" + err)
        sys.stdout.flush()
        if p.returncode != 0:
            raise Exception("scons exited with return code {}".format(p.returncode))
    except Exception as e:
        elapsed = time.time() - start
        write_timing(args, outdir, start, elapsed, returncode, "failed")
        print("Error running scons: {}\n".format(e))
        sys.stdout.flush()
        exit(1)

    write_timing(args, outdir, start, elapsed, returncode, "success")

def write_timing(args, outdir, start, elapsed, returncode, status):
    timing_file = os.path.join(outdir, "linearham_timing.txt")
    fmt = "%Y-%m-%d %H:%M:%S"
    lines = [
        "method\t{}".format(args.method),
        "sim_type\t{}".format(args.sim_type),
        "clone\t{}".format(args.clone),
        "subsample_size\t{}".format(args.subsample_size),
        "light\t{}".format(args.light),
        "mcmc_iter\t{}".format(args.mcmc_iter),
        "status\t{}".format(status),
        "returncode\t{}".format(returncode),
        "start\t{}".format(time.strftime(fmt, time.localtime(start))),
        "end\t{}".format(time.strftime(fmt, time.localtime(start + elapsed))),
        "elapsed_seconds\t{:.2f}".format(elapsed),
    ]
    try:
        with open(timing_file, "w") as f:
            f.write("\n".join(lines) + "\n")
        print("Linearham run time: {:.2f} s ({}), written to {}".format(elapsed, status, timing_file))
    except Exception as e:
        print("ERROR: Could not write timing file {}: {}".format(timing_file, e))
    sys.stdout.flush()

def main():
    parser = argparse.ArgumentParser(description="Run Partis and Linearham with specified parameters, timing the Linearham run.")
    parser.add_argument("--method", required=True, help="Method used to make simualtions")
    parser.add_argument("--sim_type", required=True, help="What kind of simulation")
    parser.add_argument("--clone", required=True, help="Clone number")
    parser.add_argument("--subsample_size", required=True, help="Subsample size (folder in the path)")
    parser.add_argument("--light", required=False, help="Light chain run?", action="store_true", default=False)
    parser.add_argument("--mcmc_iter", required=True, help="Number of MCMC iterations")

    args = parser.parse_args()
    run_partis(args)
    run_linearham(args)

if __name__ == "__main__":
    main()