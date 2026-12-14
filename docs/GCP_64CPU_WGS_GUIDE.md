# Historical Guide (v2.0.0): Running Full 24-Chromosome WGS on a 64-vCPU GCP Spot VM

> **Historical note:** This guide documents the original v2.0.0 64-vCPU setup. The reported v2.1.2 WGS benchmark ran on a 32-vCPU, 251 GiB RAM host (`n2-highmem-32`) against `minimap2 v2.31` and `vg giraffe v1.68.0`. All cloud wrapper scripts now disable uploads and host shutdown by default unless `--gcs-out` and `--poweroff` are explicitly passed.

This guide walks you through every click and command to launch a **64-vCPU / 256 GB RAM / 600 GB SSD** Google Cloud Spot VM (`n2-standard-64`), run the complete **TagAlign v2.0.0 vs. minimap2 v2.31 vs. vg giraffe v1.79** 24-chromosome human WGS benchmark (`HG002` HiFi + `HG002` ONT R10.4.1 + `HG005` HiFi + `DeepVariant 1.8.0` + `hap.py v0.3.12` GIAB v3.5 Stratifications + `Sniffles2`/`Truvari`), and bring the compact results (`wgs_full_benchmarks.tar.gz`, ~5–15 MB) straight back into this repo & manuscript.

> **Why GCP Spot?**
> - Google's `DeepVariant` & GIAB ONT R10.4.1 datasets live natively on Google Cloud Storage (`gs://deepvariant/`), downloading at **10–20 Gbps with zero egress cost**.
> - `n2-standard-64` Spot pricing in `us-central1` is **`~$0.65–$0.90 / hour`** (~5–6 hours total → **`~$4–$8` total**).
> - Our script ends with `--auto-shutdown`, so the VM powers itself off automatically when finished and **cannot rack up idle charges**.

---

## Step 1: Open Google Cloud Console & Enable Billing / Compute Engine (~2 minutes)

1. Go to **[https://console.cloud.google.com](https://console.cloud.google.com)** and sign in with your Google account.
2. Create a project (e.g., `tagalign-wgs`) or select an existing project from the top project dropdown.
   - *(New GCP accounts receive **$300 in free credits**, which easily covers dozens of full-genome runs!)*
3. Click the **Activate Cloud Shell** icon (`>_` in the top-right toolbar). This opens a ready-to-use Linux terminal right in your browser — **nothing to install on your laptop**.
4. In Cloud Shell, enable the Compute Engine API and set your default project & zone:

```bash
export PROJECT_ID="tagalign-wgs"          # <-- change to your GCP project ID
export ZONE="us-central1-a"
export BUCKET="gs://${PROJECT_ID}-results"

gcloud config set project "$PROJECT_ID"
gcloud config set compute/zone "$ZONE"
gcloud services enable compute.googleapis.com storage.googleapis.com
```

5. Check your CPU quota (new accounts sometimes start with a 24- or 32-vCPU limit in `us-central1`; if yours is `< 64`, either request a 1-minute quota bump to 64 in **IAM & Admin → Quotas → CPUs (us-central1)** or use `n2-standard-32` with `--threads 32` — takes ~9 hours, still ~$5!):

```bash
gcloud compute regions describe us-central1 --format="table(quotas.metric,quotas.limit,quotas.usage)" | grep -E "CPUS|SSD"
```

---

## Step 2: Create a Private GCS Results Bucket & Upload `tagalign` (~1 minute)

In Cloud Shell:

```bash
# 1. Create a bucket in us-central1 to store your code bundle & finished benchmark JSONs
gcloud storage buckets create "$BUCKET" --location=us-central1

# 2. Option A (if you pushed tagalign to GitHub): skip upload, we clone straight from GitHub!
#    Option B (if uploading the local tagalign-v2.0.0.tar.gz bundle we built for you):
#      In Cloud Shell, click the 3-dots menu (top right) -> "Upload" -> choose tagalign-v2.0.0.tar.gz
#      Then push it into your bucket:
gcloud storage cp tagalign-v2.0.0.tar.gz "$BUCKET/tagalign-v2.0.0.tar.gz"
```

---

## Step 3: Launch the 64-vCPU Spot VM (~60 seconds)

Create a 64-vCPU / 256 GB RAM / 600 GB balanced SSD Spot VM (`n2-standard-64`):

```bash
gcloud compute instances create tagalign-wgs-64 \
  --zone="$ZONE" \
  --machine-type=n2-standard-64 \
  --provisioning-model=SPOT \
  --instance-termination-action=STOP \
  --image-family=ubuntu-2404-lts-amd64 \
  --image-project=ubuntu-os-cloud \
  --boot-disk-size=600GB \
  --boot-disk-type=pd-balanced \
  --scopes=cloud-platform
```

> **Tip:** If `n2-standard-64` is temporarily out of Spot capacity in `us-central1-a`, try `--zone=us-central1-b`, `--zone=us-central1-c`, or `--machine-type=c3-standard-88` (88 vCPUs, 352 GB RAM!).

---

## Step 4: SSH In & Run the One-Command Turnkey Full-Genome Script

1. Connect straight from Cloud Shell:

```bash
gcloud compute ssh tagalign-wgs-64 --zone="$ZONE"
```

2. Install base dependencies (Docker, Rust, samtools, bcftools, Sniffles2, Truvari) — copy-paste this single block (~2 minutes):

```bash
set -e
sudo apt-get update
sudo apt-get install -y build-essential pkg-config libssl-dev curl git tmux \
  samtools bcftools tabix python3-pip python3-venv docker.io time
sudo usermod -aG docker "$USER"
curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh -s -- -y
source "$HOME/.cargo/env"
python3 -m venv "$HOME/bioenv"
source "$HOME/bioenv/bin/activate"
pip install -U pip sniffles truvari
```

3. Fetch `tagalign` (either from your GCS bucket or GitHub) and start the run inside `tmux` so it keeps running even if you close your browser tab:

```bash
export BUCKET="gs://tagalign-wgs-results"   # <-- match Step 1

mkdir -p "$HOME/src" && cd "$HOME/src"
gcloud storage cp "$BUCKET/tagalign-v2.0.0.tar.gz" .
tar -xzf tagalign-v2.0.0.tar.gz
cd tagalign

# Start a persistent tmux session and launch the full 24-chromosome WGS benchmark!
# (Use `sg docker` so Docker permissions are active immediately without logging out.)
tmux new -s wgs "source \$HOME/.cargo/env && source \$HOME/bioenv/bin/activate && \
  sg docker -c 'bash scripts/run_phase2_cloud_wgs.sh \
    --threads 64 \
    --work-dir \$HOME/wgs_work \
    --gcs-out $BUCKET/wgs_full \
    --auto-shutdown'"
```

- Press **`Ctrl+B` then `D`** to detach from `tmux` safely. You can close your laptop and go to sleep!
- Want to check live progress anytime? Run:
  ```bash
  gcloud compute ssh tagalign-wgs-64 --zone="$ZONE" --command="tail -n 30 ~/wgs_work/benchmarks_wgs_full/master_run.log"
  ```

---

## Step 5: Bring the Full-Genome Results Straight Back Here!

When the VM finishes (~5–6 hours) it automatically uploads `wgs_full_benchmarks.tar.gz` (~5–15 MB) to your GCS bucket and powers itself off (`STOPPED` = **$0/hr compute**).

1. Delete the stopped VM (so you don't even pay ~$0.05/hr for the 600 GB disk):
   ```bash
   gcloud compute instances delete tagalign-wgs-64 --zone="$ZONE" --quiet
   ```
2. Download the tiny results archive from Cloud Shell (or copy it straight into your **Google Drive**, which is already connected to this chat!):
   ```bash
   gcloud storage cp "$BUCKET/wgs_full/wgs_full_benchmarks.tar.gz" .
   ```
3. Share `wgs_full_benchmarks.tar.gz` in this chat (or drop it in your connected Google Drive folder). I will immediately extract every JSON/CSV into `benchmarks/wgs_full/`, regenerate every publication figure (`scripts/make_figures.py`), and rewrite the Main Text around the **empirical 24-chromosome full-genome results**!
