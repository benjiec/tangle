import argparse
import gzip
import os
from pathlib import Path, PurePosixPath
import shutil
import sys
from tempfile import TemporaryDirectory
import time
from urllib.parse import quote, unquote, urlsplit, urlunsplit
import zipfile

import requests

from tangle import open_file_to_read
from tangle.defaults import Defaults


BASE_URL = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession"
FTP_HOST = "ftp.ncbi.nlm.nih.gov"
REQUEST_TIMEOUT = (10, 60)
FEATURE_TABLE = "feature_table.txt.gz"
DATASET_PREFIX = "ncbi_dataset/data/"
METADATA_FILES = ("assembly_data_report.jsonl", "dataset_catalog.json")
FILE_TYPE_PATTERNS = {
    "GENOME_FASTA": "genomic.fna",
    "PROT_FASTA": "protein.faa",
    "GENOME_GFF": "genomic.gff",
    "RNA_FASTA": "rna.fna",
}


def is_cached(path):
    paths = (path,) if path.suffix == ".gz" else (path, path.with_name(path.name + ".gz"))
    return any(candidate.is_file() and candidate.stat().st_size > 0 for candidate in paths)


def download_file(url, destination, *, params=None, missing_ok=False):
    with requests.get(url, params=params, stream=True, timeout=REQUEST_TIMEOUT) as response:
        if response.status_code == 404 and missing_ok:
            return False
        response.raise_for_status()
        with destination.open("wb") as stream:
            for chunk in response.iter_content(chunk_size=1024 * 1024):
                stream.write(chunk)
    return True


def cache_file(staged, destination):
    if not is_cached(destination):
        destination.parent.mkdir(parents=True, exist_ok=True)
        staged.replace(destination)


def stage_dataset(accession, missing, temporary):
    archive_path = temporary / "dataset.zip"
    print_status(f"Downloading {accession} ({', '.join(missing)})")
    download_file(
        f"{BASE_URL}/{accession}/download",
        archive_path,
        params={"include_annotation_type": list(missing)},
    )
    prefix = f"{DATASET_PREFIX}{accession}/"
    staged = {}
    with zipfile.ZipFile(archive_path) as archive:
        members = {
            entry.filename[len(prefix):]: entry
            for entry in archive.infolist()
            if entry.filename.startswith(prefix)
            and "/" not in entry.filename[len(prefix):]
            and not entry.is_dir()
        }
        for kind, filename in missing.items():
            member = members.get(filename)
            if member is None and kind == "GENOME_FASTA":
                genomic = [entry for name, entry in members.items() if name.endswith("_genomic.fna")]
                if len(genomic) > 1:
                    raise ValueError(f"{accession}: multiple genomic FASTA files in NCBI package")
                if genomic:
                    member = genomic[0]
            if member is None or member.file_size == 0:
                print_status(f"{accession}: NCBI package omitted {kind} ({filename})", "WARNING")
                continue
            stage_zip_member(archive, member, temporary / filename)
            staged[filename] = temporary / filename

        for filename in METADATA_FILES:
            member_name = DATASET_PREFIX + filename
            if member_name in archive.namelist():
                stage_zip_member(archive, member_name, temporary / filename)
    return staged


def stage_zip_member(archive, member, destination):
    with archive.open(member) as source, destination.open("wb") as output:
        shutil.copyfileobj(source, output)


def feature_table_url(accession):
    with requests.get(
        f"{BASE_URL}/{accession}/links",
        params={"assembly_link_types": "FTP_LINK"},
        timeout=REQUEST_TIMEOUT,
    ) as response:
        if response.status_code == 404:
            return None
        response.raise_for_status()
        links = response.json().get("assembly_links", [])

    for link in links:
        if link.get("accession") != accession or link.get("assembly_link_type") != "FTP_LINK":
            continue
        parsed = urlsplit(link.get("resource_link", ""))
        directory = parsed.path.rstrip("/")
        basename = unquote(PurePosixPath(directory).name)
        if (
            parsed.scheme in ("ftp", "http", "https")
            and parsed.netloc == FTP_HOST
            and directory.startswith("/genomes/")
            and basename.startswith(f"{accession}_")
        ):
            filename = quote(f"{basename}_{FEATURE_TABLE}")
            return urlunsplit(("https", FTP_HOST, f"{directory}/{filename}", "", ""))
    return None


def cache_feature_table(accession, destination, temporary):
    print_status(f"Looking up {accession} ({FEATURE_TABLE})")
    url = feature_table_url(accession)
    staged = temporary / FEATURE_TABLE
    if url is None or not download_file(url, staged, missing_ok=True):
        print_status(f"{accession}: NCBI feature table unavailable", "WARNING")
        return
    with gzip.open(staged, "rb") as stream:
        if not stream.read(1):
            raise ValueError(f"{accession}: NCBI feature table is empty")
        while stream.read(1024 * 1024):
            pass
    cache_file(staged, destination)


def download_and_extract_by_accession(accession: str, cache_dir: str) -> str:
    """Download missing assembly files and the feature table to the accession cache."""
    cache_data_dir = Path(cache_dir) / "ncbi_dataset" / "data"
    accession_dir = cache_data_dir / accession
    missing = {
        kind: filename for kind, filename in FILE_TYPE_PATTERNS.items()
        if not is_cached(accession_dir / filename)
    }
    feature_table = accession_dir / FEATURE_TABLE
    if not missing and is_cached(feature_table):
        return str(accession_dir)

    cache_data_dir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".ncbi-", dir=cache_data_dir) as work:
        temporary = Path(work)
        if missing:
            for filename, staged in stage_dataset(accession, missing, temporary).items():
                cache_file(staged, accession_dir / filename)
            for filename in METADATA_FILES:
                staged = temporary / filename
                if staged.is_file():
                    cache_file(staged, cache_data_dir / filename)
        if not is_cached(feature_table):
            cache_feature_table(accession, feature_table, temporary)
    return str(accession_dir)


def print_status(message: str, level: str = "INFO"):
    """Print a timestamped status message with color coding."""
    from datetime import datetime
    timestamp = datetime.now().strftime('%Y-%m-%d %H:%M:%S')
    
    # Color codes for different levels
    colors = {
        "INFO": "\033[0;34m",    # Blue
        "SUCCESS": "\033[0;32m", # Green
        "WARNING": "\033[1;33m", # Yellow
        "ERROR": "\033[0;31m",   # Red
        "NC": "\033[0m"          # No Color
    }
    
    color = colors.get(level, colors["INFO"])
    print(f"{color}[{timestamp}] {message}{colors['NC']}")


def process_accession(accession: str, output_dir: str, delay: float = 1.0):
    """
    Process a single accession by downloading missing assembly files.
    
    Args:
        accession: The NCBI genome accession
        output_dir: The output directory for downloads
        delay: Delay between requests in seconds
        
    Returns:
        bool: True if successful, False otherwise
    """
    try:
        print_status(f"Processing: {accession}", "INFO")
        
        cache_dir = download_and_extract_by_accession(accession, output_dir)
        
        if cache_dir and os.path.exists(cache_dir):
            print_status(f"Successfully processed: {accession}", "SUCCESS")
            return True
        else:
            print_status(f"Failed to process: {accession}", "ERROR")
            return False
            
    except Exception as e:
        print_status(f"Error processing {accession}: {str(e)}", "ERROR")
        return False
    finally:
        # Apply delay if specified
        if delay > 0:
            time.sleep(delay)


def process_accession_file(accession_file: str, output_dir: str, delay: float = 1.0):
    """
    Process multiple accessions from a file.
    
    Args:
        accession_file: Path to file containing accessions
        output_dir: The output directory for downloads
        delay: Delay between requests in seconds
        
    Returns:
        tuple: (success_count, failed_count, total_count)
    """
    success_count = 0
    failed_count = 0
    total_count = 0
    
    try:
        with open_file_to_read(accession_file) as f:
            accessions = [line.strip() for line in f if line.strip() and not line.startswith('#')]
        
        total_count = len(accessions)
        print_status(f"Starting download of {total_count} genome(s)", "INFO")
        print_status(f"Output directory: {output_dir}", "INFO")
        print_status(f"Annotation types: {', '.join(FILE_TYPE_PATTERNS.keys())}", "INFO")
        print_status(f"Delay between requests: {delay}s", "INFO")
        
        for i, accession in enumerate(accessions, 1):
            print_status(f"[{i}/{total_count}] Processing: {accession}", "INFO")
            
            if process_accession(accession, output_dir, delay):
                success_count += 1
            else:
                failed_count += 1
                
    except FileNotFoundError:
        print_status(f"Error: Accession file '{accession_file}' not found", "ERROR")
        return 0, 0, 0
    except Exception as e:
        print_status(f"Error reading accession file: {str(e)}", "ERROR")
        return 0, 0, 0
    
    return success_count, failed_count, total_count


def process_single_accession(accession: str, output_dir: str, delay: float = 1.0):
    """
    Process a single accession.
    
    Args:
        accession: The NCBI genome accession
        output_dir: The output directory for downloads
        delay: Delay between requests in seconds
        
    Returns:
        tuple: (success_count, failed_count, total_count)
    """
    print_status(f"Starting download of 1 genome", "INFO")
    print_status(f"Output directory: {output_dir}", "INFO")
    print_status(f"Annotation types: {', '.join(FILE_TYPE_PATTERNS.keys())}", "INFO")
    print_status(f"Delay between requests: {delay}s", "INFO")
    
    success_count = 0
    failed_count = 0
    
    if process_accession(accession, output_dir, delay):
        success_count = 1
    else:
        failed_count = 1
    
    return success_count, failed_count, 1


def main():
    """Main function to handle command line arguments and execute downloads."""
    parser = argparse.ArgumentParser(
        description="Download NCBI genome files and feature tables",
        add_help=False  # We'll handle help manually to match the bash script
    )
    
    parser.add_argument("-o", "--output", default=Defaults.ncbi_download_dir(),
                       help="Output directory (default: ncbi-downloads)")
    parser.add_argument("-d", "--delay", type=float, default=1.0,
                       help="Delay between requests in seconds (default: 1)")
    parser.add_argument("accession")

    # Parse known args first to check for help
    args = parser.parse_args()

    accession_arg = args.accession
    output_dir = args.output
    delay = args.delay
    
    # Create output directory
    try:
        os.makedirs(output_dir, exist_ok=True)
    except Exception as e:
        print_status(f"Error: Could not create output directory '{output_dir}': {e}", "ERROR")
        sys.exit(1)
    
    # Process accessions
    if os.path.isfile(accession_arg) or accession_arg == "-":
        # Process as accession file
        success_count, failed_count, total_count = process_accession_file(
            accession_arg, output_dir, delay
        )
    else:
        # Process as single accession
        success_count, failed_count, total_count = process_single_accession(
            accession_arg, output_dir, delay
        )
    
    # Print summary
    print()
    print_status("=== DOWNLOAD SUMMARY ===", "INFO")
    print_status(f"Successful downloads: {success_count}", "SUCCESS")
    print_status(f"Failed downloads: {failed_count}", "ERROR")
    print_status(f"Total processed: {total_count}", "INFO")
    
    # List what was downloaded
    if success_count > 0:
        print()
        print_status(f"Files extracted to: {output_dir}/ncbi_dataset/data", "INFO")
        print_status("Each genome is in its own subdirectory:", "INFO")
        
        data_dir = os.path.join(output_dir, "ncbi_dataset", "data")
        if os.path.exists(data_dir):
            for item in os.listdir(data_dir):
                item_path = os.path.join(data_dir, item)
                if os.path.isdir(item_path) and not item.startswith('.'):
                    print(f"  {item}")
    
    # Exit with appropriate code
    if failed_count == 0:
        print_status("All downloads completed successfully!", "SUCCESS")
        sys.exit(0)
    else:
        print_status("Some downloads failed. Check the log above for details.", "WARNING")
        sys.exit(1)


if __name__ == "__main__":
    main()
