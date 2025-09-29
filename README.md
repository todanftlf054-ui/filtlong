# filtlong

#!/usr/bin/env bash
set -euo pipefail

IN_DIR="/HDD/HDD3/ILTV_2509/03_kraken/ONT"
OUT_DIR="/HDD/HDD3/ILTV_2509/02_filter/ONT_5000"
TMP_DIR="${OUT_DIR}/_tmp"
MIN_LEN=5000

mkdir -p "$OUT_DIR" "$TMP_DIR"

FILES=(
  "KOMI_seed_viruses.fastq"
  "KBNP_seed_viruses.fastq"
  "J_711904_viruses.fastq"
)

dedup_fastq() {
  # FASTQ 헤더의 첫 토큰(공백 전)만 기준으로 중복을 검사하고, 중복이면 _dupN 접미사를 첫 토큰에만 부여
  # '+' 라인은 깔끔하게 '+'로 통일
  # 사용법: dedup_fastq input.fastq output.fastq
  awk '
    NR%4==1 {
      # 헤더 라인
      line=$0
      sub(/\r$/,"",line)                  # CR 제거
      split(line, a, /[ \t]+/)            # 공백/탭 기준 분할
      first=a[1]                           # 첫 토큰 (@READID)
      name=first
      sub(/^@/,"",name)                    # @ 제거해서 순수 ID 추출

      cnt[name]++
      if (cnt[name] > 1) {
        # 첫 토큰만 바꿈: @READID -> @READID_dupN
        a[1] = "@" name "_dup" cnt[name]
      } else {
        a[1] = "@" name
      }

      # 헤더 재조립 (첫 토큰만 교체, 나머지 메타데이터 유지)
      out=a[1]
      for (i=2; i<=length(a); i++) {
        if (a[i] != "") out = out " " a[i]
      }
      print out
      next
    }
    NR%4==2 { sub(/\r$/,""); print; next }   # 시퀀스
    NR%4==3 { print "+"; next }              # 플러스 라인 정규화
    { sub(/\r$/,""); print }                 # 품질 라인
  ' "$1" > "$2"
}

for F in "${FILES[@]}"; do
  SAMPLE=$(basename "$F" .fastq)
  IN="${IN_DIR}/${F}"
  DEDUP="${TMP_DIR}/${SAMPLE}.dedup.fastq"
  OUT="${OUT_DIR}/${SAMPLE}_min${MIN_LEN}.fastq"

  echo "[INFO] De-duplicating read names for ${SAMPLE}"
  dedup_fastq "$IN" "$DEDUP"

  # (선택) 중복 검증: 헤더 첫 토큰 기준 중복이 남아있는지 확인
  DUP_CNT=$(awk 'NR%4==1{h=$1; sub(/^@/,"",h); print h}' "$DEDUP" | sort | uniq -d | wc -l)
  if [[ "$DUP_CNT" -gt 0 ]]; then
    echo "[WARN] ${SAMPLE}: dedup 후에도 중복 ${DUP_CNT}개 발견"
  fi

  echo "[INFO] Running filtlong (${SAMPLE}) --min_length ${MIN_LEN}"
  filtlong --min_length "$MIN_LEN" "$DEDUP" > "$OUT"

  echo "[OK] ${OUT}"
done

echo "[INFO] All done. Outputs in: $OUT_DIR"
