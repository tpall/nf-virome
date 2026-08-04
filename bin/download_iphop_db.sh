#!/usr/bin/env bash
#
# Download + extract the iPHoP base database on the HPC, via its split parts.
# Fetches the current default db (iPHoP_db_Jun25_rw = iPHoP.latest_rw, extracts
# to Jun_2025_pub_rw). Point --iphop_db (or build_iphop_db.sh BASE_DB) at the
# extracted dir.
#
# Why parts and not the monolithic tarball: a single stream from NERSC to the
# HPC sustains ~1.8 MB/s, i.e. ~47 h for the 278 GiB db — longer than any sane
# retry window. The same db is published as 28 x 10 GiB parts, and 6 concurrent
# streams measured ~95 MB/s aggregate (2026-08-04), i.e. ~1 h for the whole db.
#
# Every part is md5-checked against the published manifest before it is used, so
# a truncated or corrupt part is refetched rather than silently concatenated.
# The parts are then streamed straight into tar, so the 278 GiB never exists
# twice on disk.
#
# Run detached so it survives logout and keeps retrying if NERSC is down:
#   screen -dmS iphop_dl bin/download_iphop_db.sh /gpfs/space/projects/preterm/databases/iphop
#   screen -r iphop_dl        # reattach
#   tail -f <dest>/iphop_download.log
#
# Idempotent: verified parts are skipped (via .ok markers, no rehashing),
# partial parts resume, and a completed extraction no-ops.
#
set -uo pipefail

BASE_URL="${BASE_URL:-https://portal.nersc.gov/cfs/m342/iphop/db}"
DB="${DB:-iPHoP_db_Jun25_rw.tar.gz}"   # current default; == iPHoP.latest_rw.tar.gz

# ---------------------------------------------------------------------------
# Internal single-part worker (the xargs fan-out below re-invokes the script
# with this flag; DEST/BASE_URL come through the environment).
# ---------------------------------------------------------------------------
if [[ "${1:-}" == "--fetch-part" ]]; then
    part="$2"; want="$3"
    f="${IPHOP_DEST}/${part}"
    if [[ -s "${f}" && -f "${f}.ok" && "$(cat "${f}.ok")" == "${want}" ]]; then
        echo "$(date +%T) ok (cached)  ${part}"
        exit 0
    fi
    # Resume rather than restart; the md5 below is the real gate, so curl's own
    # exit code is only worth logging (a 416 on an already-complete part is not
    # a failure).
    curl -sS -f -C - --connect-timeout 30 --retry 3 --retry-delay 10 \
         -o "${f}" "${BASE_URL}/${part}"
    rc=$?
    got=$(md5sum "${f}" 2>/dev/null | cut -d' ' -f1)
    if [[ "${got}" == "${want}" ]]; then
        printf '%s\n' "${want}" > "${f}.ok"
        echo "$(date +%T) ok           ${part} ($(du -h "${f}" | cut -f1))"
        exit 0
    fi
    echo "$(date +%T) FAIL         ${part} (curl rc=${rc}, md5 mismatch) — dropping for refetch"
    rm -f "${f}" "${f}.ok"
    exit 1
fi

# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------
SELF="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/$(basename "${BASH_SOURCE[0]}")"
DEST="${1:-/gpfs/space/projects/preterm/databases/iphop}"
LOG="${DEST}/iphop_download.log"
JOBS="${JOBS:-6}"                    # concurrent part downloads
PASSES="${PASSES:-12}"               # sweeps over still-missing parts
RETRY_SLEEP="${RETRY_SLEEP:-600}"    # between sweeps, while NERSC is down
NEED_GIB="${NEED_GIB:-600}"          # 278 GiB of parts + the extracted db

mkdir -p "${DEST}"
export IPHOP_DEST="${DEST}" BASE_URL
exec > >(tee -a "${LOG}") 2>&1
echo "$(date) === start; dest=${DEST} db=${DB} jobs=${JOBS}"

avail_gib=$(df -BG --output=avail "${DEST}" 2>/dev/null | tail -1 | tr -dc '0-9')
if [[ -n "${avail_gib}" && "${avail_gib}" -lt "${NEED_GIB}" ]]; then
    echo "$(date) WARNING: only ${avail_gib} GiB free at ${DEST}, want ~${NEED_GIB} GiB"
fi

if [[ -f "${DEST}/.extracted_${DB}" ]]; then
    echo "$(date) already extracted ($(cat "${DEST}/.extracted_${DB}")); nothing to do"
    exit 0
fi

# --- manifest --------------------------------------------------------------
MAN="${DEST}/${DB}.md5"
if [[ ! -s "${MAN}" ]]; then
    echo "$(date) fetching manifest ${DB}.md5"
    curl -sS -f --connect-timeout 30 --retry 5 --retry-delay 30 -o "${MAN}" "${BASE_URL}/${DB}.md5" || {
        echo "$(date) cannot fetch manifest — NERSC portal unreachable; aborting"
        rm -f "${MAN}"; exit 1
    }
fi

# Manifest lines: "<md5>  <file>", one per part plus the whole tarball, and a
# trailing bare line naming the extracted dir.
mapfile -t PARTS < <(awk -v db="${DB}" 'NF==2 && $2 ~ "^"db"\\.[0-9][0-9]$" {print $2, $1}' "${MAN}" | sort)
DBDIR=$(awk 'NF==1 {last=$1} END {print last}' "${MAN}")
if [[ ${#PARTS[@]} -eq 0 ]]; then
    echo "$(date) manifest lists no parts for ${DB}; aborting"
    exit 1
fi
echo "$(date) manifest: ${#PARTS[@]} parts, extracts to '${DBDIR}'"

# --- download sweeps -------------------------------------------------------
for pass in $(seq 1 "${PASSES}"); do
    todo=()
    for entry in "${PARTS[@]}"; do
        read -r part want <<<"${entry}"
        f="${DEST}/${part}"
        [[ -s "${f}" && -f "${f}.ok" && "$(cat "${f}.ok")" == "${want}" ]] && continue
        todo+=("${part}" "${want}")
    done
    n=$(( ${#todo[@]} / 2 ))
    [[ ${n} -eq 0 ]] && { echo "$(date) all ${#PARTS[@]} parts present and verified"; break; }

    echo "$(date) pass ${pass}/${PASSES}: ${n} part(s) to fetch, ${JOBS} at a time"
    printf '%s\n' "${todo[@]}" | xargs -P "${JOBS}" -n 2 "${SELF}" --fetch-part

    remaining=0
    for entry in "${PARTS[@]}"; do
        read -r part want <<<"${entry}"
        f="${DEST}/${part}"
        [[ -s "${f}" && -f "${f}.ok" && "$(cat "${f}.ok")" == "${want}" ]] || remaining=$((remaining + 1))
    done
    [[ ${remaining} -eq 0 ]] && { echo "$(date) all ${#PARTS[@]} parts verified"; break; }
    if [[ ${pass} -eq ${PASSES} ]]; then
        echo "$(date) gave up after ${PASSES} passes with ${remaining} part(s) missing"
        exit 1
    fi
    echo "$(date) ${remaining} part(s) still missing; next sweep in $((RETRY_SLEEP / 60)) min"
    sleep "${RETRY_SLEEP}"
done

# --- extract ---------------------------------------------------------------
# Stream the parts through tar so the concatenated tarball is never written.
DECOMP="gzip -dc"
command -v pigz >/dev/null && DECOMP="pigz -dc"
echo "$(date) extracting (${DECOMP}) → ${DEST}/${DBDIR}"
if ! cat "${DEST}/${DB}."[0-9][0-9] | ${DECOMP} | tar -C "${DEST}" -xf -; then
    echo "$(date) extraction FAILED; parts are kept, rerun to retry"
    exit 1
fi

date > "${DEST}/.extracted_${DB}"
echo "$(date) === DONE. iphop_db = ${DEST}/${DBDIR} ($(du -sh "${DEST}/${DBDIR}" 2>/dev/null | cut -f1))"
echo "Point the pipeline at:  --iphop_db ${DEST}/${DBDIR}"
echo "(or build_iphop_db.sh with BASE_DB=${DEST}/${DBDIR})"
echo "Parts kept at ${DEST}/${DB}.* — reclaim ~278 GiB once the db is verified working:"
echo "  rm -f ${DEST}/${DB}.[0-9][0-9] ${DEST}/${DB}.[0-9][0-9].ok"
