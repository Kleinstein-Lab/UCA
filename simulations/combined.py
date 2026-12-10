import argparse
import subprocess
import os
import sys

def get_base(args):
    if args.light:
        return os.path.join("/linearham/work", args.method, args.sim_type, args.time, args.clone + "/light")
    else:
        if args.method == "bcr_phylo":
            return os.path.join("/linearham/work", args.method, args.sim_type, args.time, args.clone)
        else:
            return os.path.join("/linearham/work", args.method, args.sim_type, args.time, args.clone + "/heavy")

def run_partis(args):
    print("Running Partis on clone: {}, time: {}".format(
        args.clone, args.time))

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
    print("Running Linearham with clone: {}, time: {}, MCMC iterations: {}".format(
        args.clone, args.time, args.mcmc_iter))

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

    try:
        p = subprocess.Popen(scons_command, cwd="/linearham", stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        out, err = p.communicate()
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
        print("Error running scons: {}\n".format(e))
        sys.stdout.flush()
        exit(1)

def main():
    parser = argparse.ArgumentParser(description="Run Partis and Linearham with specified parameters.")
    parser.add_argument("--method", required=True, help="Method used to make simualtions")
    parser.add_argument("--sim_type", required=True, help="What kind of simulation")
    parser.add_argument("--clone", required=True, help="Clone number")
    parser.add_argument("--time", required=True, help="Sample time")
    parser.add_argument("--light", required=False, help="Light chain run?", action="store_true", default=False)
    parser.add_argument("--mcmc_iter", required=True, help="Number of MCMC iterations")

    args = parser.parse_args()
    run_partis(args)
    run_linearham(args)

if __name__ == "__main__":
    main()