#!/usr/bin/env bash
# Módulo 2 — descarga robusta de un par de FASTQ desde ENA.
#
#   download_fastq_pair.sh URL_R1 URL_R2 OUT_R1 OUT_R2 MAX_PAIRS LOG
#
# MAX_PAIRS > 0: descarga solo el comienzo de cada .fastq.gz mediante peticiones
#   HTTP por rango de bytes (reanudables: si la conexión se corta, se continúa
#   desde el último byte recibido), descomprime lo descargado y conserva el mismo
#   número de lecturas completas en R1 y R2 (pares sincronizados).
# MAX_PAIRS = 0: descarga los archivos completos (wget -c, reanudable).
set -uo pipefail
URL1=$1; URL2=$2; OUT1=$3; OUT2=$4; MAXP=$5; LOG=$6
BYTES_PER_READ=${BYTES_PER_READ:-130}   # ~150 pb por lectura en gzip; margen de sobra
TRIES=${TRIES:-30}
: > "$LOG"
log() { echo "[$(date +%T)] $*" >> "$LOG"; }

fetch_range() {  # url destino bytes_objetivo
    local url=$1 dst=$2 want=$3 have total
    total=$(curl -sSIL --max-time 60 "$url" | tr -d '\r' | awk 'tolower($1)=="content-length:"{v=$2} END{print v+0}')
    if [ "${total:-0}" -gt 0 ] && [ "$want" -gt "$total" ]; then want=$total; fi
    log "$(basename "$url"): objetivo $want bytes (archivo completo: ${total:-?})"
    : > "$dst"
    for i in $(seq 1 "$TRIES"); do
        have=$(stat -c%s "$dst")
        [ "$have" -ge "$want" ] && break
        curl -sSL --max-time 900 --speed-limit 1000 --speed-time 60 \
             -r "${have}-$((want - 1))" "$url" >> "$dst" 2>> "$LOG"
        log "  intento $i: $(stat -c%s "$dst") / $want bytes"
        [ "$(stat -c%s "$dst")" -ge "$want" ] || sleep $((i < 3 ? 3 * i : 10))
    done
    [ "$(stat -c%s "$dst")" -ge "$want" ] || { log "ERROR: no se completó la descarga"; return 1; }
}

fetch_full() {  # url destino
    for i in $(seq 1 "$TRIES"); do
        wget -c -q --timeout=120 -O "$2" "$1" 2>> "$LOG" && gzip -t "$2" 2>/dev/null && return 0
        log "  wget intento $i falló; reanudando"; sleep 10
    done
    return 1
}

tmp1="$OUT1.part"; tmp2="$OUT2.part"
if [ "$MAXP" -eq 0 ]; then
    fetch_full "$URL1" "$tmp1" && fetch_full "$URL2" "$tmp2" || exit 1
    mv "$tmp1" "$OUT1"; mv "$tmp2" "$OUT2"; log "OK (archivos completos)"; exit 0
fi

want=$((MAXP * BYTES_PER_READ))
fetch_range "$URL1" "$tmp1.gz" "$want" || exit 1
fetch_range "$URL2" "$tmp2.gz" "$want" || exit 1

# Descomprimir lo descargado (el último bloque gzip está truncado: es esperado)
maxl=$((4 * MAXP))
gzip -dc "$tmp1.gz" 2>/dev/null | head -n "$maxl" > "$tmp1.fq"
gzip -dc "$tmp2.gz" 2>/dev/null | head -n "$maxl" > "$tmp2.fq"
n1=$(wc -l < "$tmp1.fq"); n2=$(wc -l < "$tmp2.fq")
reads=$(( (n1 < n2 ? n1 : n2) / 4 ))
log "lecturas completas: R1=$((n1 / 4)) R2=$((n2 / 4)) -> se conservan $reads pares"
[ "$reads" -ge 1000 ] || { log "ERROR: muy pocas lecturas"; exit 1; }

head -n $((4 * reads)) "$tmp1.fq" | gzip -1 > "$tmp1"
head -n $((4 * reads)) "$tmp2.fq" | gzip -1 > "$tmp2"
# Verificar que el último par corresponde a la misma lectura
id1=$(gzip -dc "$tmp1" | tail -n 4 | head -1 | awk '{print $1}' | sed 's#/[12]$##')
id2=$(gzip -dc "$tmp2" | tail -n 4 | head -1 | awk '{print $1}' | sed 's#/[12]$##')
[ "$id1" = "$id2" ] || { log "ERROR: R1 y R2 desincronizados ($id1 vs $id2)"; exit 1; }
rm -f "$tmp1.gz" "$tmp2.gz" "$tmp1.fq" "$tmp2.fq"
mv "$tmp1" "$OUT1"; mv "$tmp2" "$OUT2"
log "OK: $reads pares; último par $id1"
