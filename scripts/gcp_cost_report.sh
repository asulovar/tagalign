#!/usr/bin/env bash
set -euo pipefail

PROJECT="${1:-${GCP_PROJECT:-your-gcp-project}}"
DAYS="${2:-14}"
BILLING_ID="${GCP_BILLING_ACCOUNT:-}"

echo "============================================================"
echo "GCP Resource & Estimated Spend Breakdown — Project: $PROJECT"
echo "============================================================"

echo ""
echo "--- 1. Current Compute Engine VMs ---"
gcloud compute instances list --project="$PROJECT" \
  --format="table(name,zone.basename(),machineType.basename(),status,creationTimestamp)"

echo ""
echo "--- 2. Current Persistent Disks (still billing while VM exists) ---"
gcloud compute disks list --project="$PROJECT" \
  --format="table(name,zone.basename(),type.basename(),sizeGb,status)"

echo ""
echo "--- 3. GCS Bucket Storage (${GCS_BUCKET:-gs://your-tagalign-results}) ---"
gcloud storage du -s --readable-sizes ${GCS_BUCKET:-gs://your-tagalign-results} 2>/dev/null || echo "(could not query GCS bucket)"

echo ""
echo "--- 4. Exact VM Uptime & Estimated Compute Cost (from Cloud Audit Logs, last ${DAYS}d) ---"
SINCE="$(python3 -c "import datetime; print((datetime.datetime.now(datetime.timezone.utc) - datetime.timedelta(days=${DAYS})).strftime('%Y-%m-%dT%H:%M:%SZ'))")"

gcloud logging read \
  "resource.type=\"gce_instance\" AND timestamp>=\"${SINCE}\" AND (protoPayload.methodName:(\"instances.insert\" OR \"instances.start\" OR \"instances.stop\" OR \"instances.delete\" OR \"instance.guestTerminate\" OR \"instance.terminateOnHostMaintenance\"))" \
  --project="$PROJECT" \
  --limit=500 \
  --format=json > /tmp/gcp_vm_events.json 2>/dev/null || echo "[]" > /tmp/gcp_vm_events.json

gcloud compute instances list --project="$PROJECT" --format=json > /tmp/gcp_vm_current.json 2>/dev/null || echo "[]" > /tmp/gcp_vm_current.json

python3 - <<'PY'
import datetime, json

RATES_USD_HR = {
    "n2-highmem-32": 2.08,
    "n2-highmem-64": 4.16,
    "n2-highmem-96": 6.24,
    "n2-standard-32": 1.55,
    "n2-highcpu-32": 1.15,
}
DEFAULT_RATE = 2.08

def parse_ts(s):
    return datetime.datetime.fromisoformat(s.replace("Z", "+00:00"))

current = {v["name"]: v for v in json.load(open("/tmp/gcp_vm_current.json"))}
events = json.load(open("/tmp/gcp_vm_events.json"))

by_vm = {}
vm_mtype = {}
for name, v in current.items():
    vm_mtype[name] = v.get("machineType", "").split("/")[-1]

for e in events:
    p = e.get("protoPayload", {})
    op = e.get("operation", {})
    if op.get("last") is False and op.get("first") is not True:
        continue
    m = p.get("methodName", "")
    rname = p.get("resourceName", "").split("/")[-1]
    if not rname:
        continue
    ts = parse_ts(e["timestamp"])
    req = p.get("request", {})
    if "machineType" in req:
        vm_mtype[rname] = str(req["machineType"]).split("/")[-1]
    kind = None
    if any(k in m for k in ("instances.insert", "instances.start")):
        kind = "UP"
    elif any(k in m for k in ("instances.stop", "instances.delete", "guestTerminate")):
        kind = "DOWN"
    if kind:
        by_vm.setdefault(rname, []).append((ts, kind, m))

now = datetime.datetime.now(datetime.timezone.utc)
total_usd = 0.0
print(f"{'VM Name':22s} | {'Machine Type':15s} | {'Rate/hr':7s} | {'Est. Hours':10s} | {'Est. USD':9s} | Status")
print("-" * 85)
for vm in sorted(set(list(by_vm.keys()) + list(current.keys()))):
    ev = sorted(by_vm.get(vm, []), key=lambda x: x[0])
    # Deduplicate consecutive same-kind transitions within 90s (first+last audit records)
    clean = []
    for ts, kind, m in ev:
        if clean and clean[-1][1] == kind and (ts - clean[-1][0]).total_seconds() < 90:
            continue
        clean.append((ts, kind))
    hrs = 0.0
    up_since = None
    for ts, kind in clean:
        if kind == "UP" and up_since is None:
            up_since = ts
        elif kind == "DOWN" and up_since is not None:
            hrs += max(0.0, (ts - up_since).total_seconds() / 3600.0)
            up_since = None
    st = current.get(vm, {}).get("status", "DELETED")
    if up_since is not None and st == "RUNNING":
        hrs += max(0.0, (now - up_since).total_seconds() / 3600.0)
    mtype = vm_mtype.get(vm, "n2-highmem-32")
    rate = RATES_USD_HR.get(mtype, DEFAULT_RATE)
    usd = hrs * rate
    total_usd += usd
    print(f"{vm:22s} | {mtype:15s} | ${rate:6.2f} | {hrs:10.2f} | ${usd:8.2f} | {st}")

print("-" * 85)
print(f"Estimated Compute Subtotal (on-demand list rates, excludes disks/egress): ${total_usd:.2f}")
PY

echo ""
echo "--- 5. Official Exact Dollar Invoice (Google Cloud Billing Console) ---"
echo "Open in browser for exact billed dollars (including disks, GCS, and any discounts):"
echo "  https://console.cloud.google.com/billing/${BILLING_ID}/reports"
