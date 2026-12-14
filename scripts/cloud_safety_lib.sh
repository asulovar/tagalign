#!/usr/bin/env bash
# Shared opt-in cloud upload and shutdown safety helper for TagAlign cloud scripts.
#
# Safety defaults:
#   - NO cloud upload unless --gcs-out <gs://bucket/prefix> is explicitly provided.
#   - NO read-level / VCF archive upload unless --include-reads is explicitly set.
#   - NO host shutdown unless --poweroff / --auto-shutdown is explicitly set.
#   - Preserves original script exit status, and fails if a requested upload fails.

tagalign_upload_artifacts() {
  local tag="$1"
  local work_dir="$2"
  local out_dir="$3"
  local gcs_out="$4"
  local include_reads="${5:-0}"

  if [[ -z "$gcs_out" ]]; then
    echo "[$tag] No --gcs-out provided; skipping cloud upload."
    return 0
  fi

  local dest="${gcs_out%/}"
  local -a files_to_upload=()
  if [[ -f "$work_dir/wgs_full_benchmarks.tar.gz" ]]; then
    files_to_upload+=("$work_dir/wgs_full_benchmarks.tar.gz")
  fi
  if [[ "$include_reads" -eq 1 ]]; then
    if [[ -f "$work_dir/wgs_vcfs.tar.gz" ]]; then
      files_to_upload+=("$work_dir/wgs_vcfs.tar.gz")
    fi
    if [[ -f "$work_dir/igv_slices.tar.gz" ]]; then
      files_to_upload+=("$work_dir/igv_slices.tar.gz")
    fi
  else
    if [[ -f "$work_dir/wgs_vcfs.tar.gz" || -f "$work_dir/igv_slices.tar.gz" ]]; then
      echo "[$tag] Skipping VCF/read-slice archives (pass --include-reads to opt in)."
    fi
  fi

  echo "[$tag] Planned upload destination: $dest"
  for f in "${files_to_upload[@]}"; do
    echo "[$tag]   artifact: $f"
  done
  if [[ -d "$out_dir" ]]; then
    echo "[$tag]   directory: $out_dir"
  fi

  local upload_rc=0
  for f in "${files_to_upload[@]}"; do
    local base
    base="$(basename "$f")"
    if ! gcloud storage cp "$f" "${dest}/${base}"; then
      echo "[$tag] ERROR: Failed to upload $f to ${dest}/${base}" >&2
      upload_rc=1
    fi
  done
  if [[ -d "$out_dir" ]]; then
    if ! gcloud storage cp -r "$out_dir" "${dest}/"; then
      echo "[$tag] ERROR: Failed to upload directory $out_dir to ${dest}/" >&2
      upload_rc=1
    fi
  fi
  return "$upload_rc"
}

tagalign_safe_exit_hook() {
  local rc="$1"
  local tag="$2"
  local work_dir="$3"
  local out_dir="$4"
  local gcs_out="${5:-}"
  local include_reads="${6:-0}"
  local allow_poweroff="${7:-0}"
  local delay="${TAGALIGN_POWEROFF_DELAY:-30}"

  echo "============================================================"
  echo "[$tag] Exiting with status $rc at $(date -u)"
  if [[ -d "$out_dir" ]]; then
    tar -C "$work_dir" -czf "$work_dir/wgs_full_benchmarks.tar.gz" "$(basename "$out_dir")" || true
  fi

  local final_rc="$rc"
  if [[ -n "$gcs_out" ]]; then
    if ! tagalign_upload_artifacts "$tag" "$work_dir" "$out_dir" "$gcs_out" "$include_reads"; then
      if [[ "$final_rc" -eq 0 ]]; then
        final_rc=1
      fi
    fi
  else
    echo "[$tag] No --gcs-out provided; keeping all artifacts local in $work_dir."
  fi

  if [[ "$allow_poweroff" -eq 1 ]]; then
    echo "[$tag] --poweroff requested -> powering off VM in ${delay}s..."
    if [[ "$delay" -gt 0 ]]; then
      sleep "$delay"
    fi
    sudo poweroff || true
  else
    echo "[$tag] No --poweroff requested; leaving host running."
  fi

  exit "$final_rc"
}
