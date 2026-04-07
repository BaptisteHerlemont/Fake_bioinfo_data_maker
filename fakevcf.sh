#!/usr/bin/env bash

set -euo pipefail

PROGRAM_NAME="${0##*/}"

samples=1
sites=10
output=""
seed=""
chrom="chr1"
start_pos=1000
sample_prefix="sample"
variant_types_csv=""
sv_types_csv="DEL,DUP,INV,INS"
max_alt_alleles=3
allelicity_mode="mixed"

pct_snp=""
pct_indel=""
pct_mnp=""
pct_sv=""

pct_hom_ref=""
pct_het=""
pct_hom_alt=""
pct_missing=""
pct_genotype_12=""

pct_biallelic=""
pct_multiallelic=""

variant_pct_mode=0
genotype_pct_mode=0
allelicity_pct_mode=0
allelicity_mode_set=0
effective_pct_biallelic=0
effective_pct_multiallelic=0
rng_state=0
RAND_RESULT=0
current_pos=0

variant_types=()
variant_weights=()
sv_types=()
genotype_labels=()
genotype_weights=()

die() {
  printf 'Error: %s\n' "$1" >&2
  exit 1
}

usage() {
  cat <<EOF
Usage: ${PROGRAM_NAME} [options]

Generate synthetic but structurally valid VCF records.

Core options:
  --samples <N>              Number of samples (default: ${samples})
  --sites <N>                Number of variant sites (default: ${sites})
  --output <file>            Write output to a file instead of stdout
  --seed <N>                 Seed for reproducible generation
  --chrom <name>             CHROM value to use (default: ${chrom})
  --start-pos <N>            Starting POS value (default: ${start_pos})
  --sample-prefix <prefix>   Sample name prefix (default: ${sample_prefix})
  --help                     Show this help message

Variant content:
  --variant-types <list>     Allowed types: SNP,INDEL,MNP,SV
  --sv-types <list>          Allowed SV symbolic alleles: DEL,DUP,INV,INS
  --allelicity <mode>        biallelic | multiallelic | mixed (default: mixed)
  --max-alt-alleles <N>      Max ALT alleles on multiallelic sites (default: ${max_alt_alleles})

Variant percentages:
  --pct-snp <0-100>
  --pct-indel <0-100>
  --pct-mnp <0-100>
  --pct-sv <0-100>
  When any variant percentage is provided, the four percentages must total 100.

Genotype percentages:
  --pct-hom-ref <0-100>      0/0
  --pct-het <0-100>          0/1 on biallelic, 0/x on multiallelic
  --pct-hom-alt <0-100>      1/1 on biallelic, x/x on multiallelic
  --pct-missing <0-100>      ./.
  --pct-genotype-12 <0-100>  1/2-like genotypes on multiallelic sites
  When any genotype percentage is provided, all genotype percentages in use must total 100.

Allelicity percentages:
  --pct-biallelic <0-100>
  --pct-multiallelic <0-100>
  When any allelicity percentage is provided, the two percentages must total 100.

Examples:
  ./${PROGRAM_NAME} --samples 1 --sites 100 --variant-types SNP --output test1.vcf
  ./${PROGRAM_NAME} --samples 10 --sites 500 --pct-snp 60 --pct-indel 20 --pct-mnp 10 --pct-sv 10 --output cohort.vcf
  ./${PROGRAM_NAME} --samples 20 --sites 1 --pct-hom-ref 20 --pct-het 50 --pct-hom-alt 20 --pct-missing 10 --output one_site_many_samples.vcf
  ./${PROGRAM_NAME} --samples 8 --sites 200 --pct-biallelic 70 --pct-multiallelic 30 --output mixed_allelicity.vcf
EOF
}

to_upper() {
  printf '%s' "$1" | tr '[:lower:]' '[:upper:]'
}

is_non_negative_int() {
  [[ "$1" =~ ^[0-9]+$ ]]
}

require_positive_int() {
  local value="$1"
  local name="$2"
  is_non_negative_int "$value" || die "${name} must be a positive integer"
  (( value >= 1 )) || die "${name} must be >= 1"
}

require_percentage() {
  local value="$1"
  local name="$2"
  is_non_negative_int "$value" || die "${name} must be an integer between 0 and 100"
  (( value >= 0 && value <= 100 )) || die "${name} must be between 0 and 100"
}

split_csv() {
  local raw="$1"
  local -a items=()
  local item

  IFS=',' read -r -a items <<< "$raw"
  for item in "${items[@]}"; do
    item="${item//[[:space:]]/}"
    [[ -n "$item" ]] || die "CSV list contains an empty item: ${raw}"
    printf '%s\n' "$item"
  done
}

contains_token() {
  local needle="$1"
  shift
  local token
  for token in "$@"; do
    [[ "$token" == "$needle" ]] && return 0
  done
  return 1
}

assign_uniform_weights() {
  local count="$1"
  local index
  local base remainder

  base=$(( 100 / count ))
  remainder=$(( 100 % count ))

  for (( index = 0; index < count; index++ )); do
    variant_weights[index]=$base
    if (( index < remainder )); then
      variant_weights[index]=$(( variant_weights[index] + 1 ))
    fi
  done
}

validate_variant_types() {
  local -a requested=()
  local token upper
  local seen=0

  if [[ -n "$variant_types_csv" ]]; then
    while IFS= read -r token; do
      upper="$(to_upper "$token")"
      case "$upper" in
        SNP|INDEL|MNP|SV)
          contains_token "$upper" "${requested[@]}" || requested+=("$upper")
          ;;
        *)
          die "Unsupported variant type: ${token}"
          ;;
      esac
    done < <(split_csv "$variant_types_csv")
  else
    requested=(SNP INDEL MNP SV)
  fi

  if (( variant_pct_mode == 1 )); then
    [[ -z "$variant_types_csv" ]] || die "--variant-types cannot be combined with --pct-snp/--pct-indel/--pct-mnp/--pct-sv"

    variant_types=()
    variant_weights=()

    if [[ -n "$pct_snp" ]]; then
      variant_types+=("SNP")
      variant_weights+=("$pct_snp")
      (( pct_snp > 0 )) && seen=1
    fi
    if [[ -n "$pct_indel" ]]; then
      variant_types+=("INDEL")
      variant_weights+=("$pct_indel")
      (( pct_indel > 0 )) && seen=1
    fi
    if [[ -n "$pct_mnp" ]]; then
      variant_types+=("MNP")
      variant_weights+=("$pct_mnp")
      (( pct_mnp > 0 )) && seen=1
    fi
    if [[ -n "$pct_sv" ]]; then
      variant_types+=("SV")
      variant_weights+=("$pct_sv")
      (( pct_sv > 0 )) && seen=1
    fi

    (( seen == 1 )) || die "At least one variant type percentage must be greater than 0"
  else
    variant_types=("${requested[@]}")
    variant_weights=()
    assign_uniform_weights "${#variant_types[@]}"
  fi
}

validate_sv_types() {
  local token upper
  local -a requested=()

  while IFS= read -r token; do
    upper="$(to_upper "$token")"
    case "$upper" in
      DEL|DUP|INV|INS)
        contains_token "$upper" "${requested[@]}" || requested+=("$upper")
        ;;
      *)
        die "Unsupported SV type: ${token}"
        ;;
    esac
  done < <(split_csv "$sv_types_csv")

  ((${#requested[@]} >= 1)) || die "At least one SV type must be provided"
  sv_types=("${requested[@]}")
}

configure_genotypes() {
  local default_hom_ref=40
  local default_het=30
  local default_hom_alt=20
  local default_missing=10
  local default_g12=0

  genotype_labels=(hom_ref het hom_alt missing genotype_12)
  genotype_weights=()

  if (( genotype_pct_mode == 1 )); then
    genotype_weights+=("${pct_hom_ref:-0}")
    genotype_weights+=("${pct_het:-0}")
    genotype_weights+=("${pct_hom_alt:-0}")
    genotype_weights+=("${pct_missing:-0}")
    genotype_weights+=("${pct_genotype_12:-0}")
  else
    genotype_weights+=("$default_hom_ref" "$default_het" "$default_hom_alt" "$default_missing" "$default_g12")
  fi
}

get_genotype_weight() {
  local label="$1"
  local index
  for (( index = 0; index < ${#genotype_labels[@]}; index++ )); do
    if [[ "${genotype_labels[index]}" == "$label" ]]; then
      printf '%s\n' "${genotype_weights[index]}"
      return
    fi
  done
  printf '0\n'
}

validate_percentage_totals() {
  local total

  if (( variant_pct_mode == 1 )); then
    total=$(( ${pct_snp:-0} + ${pct_indel:-0} + ${pct_mnp:-0} + ${pct_sv:-0} ))
    (( total == 100 )) || die "Variant percentages must total 100"
  fi

  if (( genotype_pct_mode == 1 )); then
    total=$(( ${pct_hom_ref:-0} + ${pct_het:-0} + ${pct_hom_alt:-0} + ${pct_missing:-0} + ${pct_genotype_12:-0} ))
    (( total == 100 )) || die "Genotype percentages must total 100"
  fi

  if (( allelicity_pct_mode == 1 )); then
    total=$(( ${pct_biallelic:-0} + ${pct_multiallelic:-0} ))
    (( total == 100 )) || die "Allelicity percentages must total 100"
  fi
}

supports_multiallelic_type() {
  local type="$1"
  case "$type" in
    SNP|INDEL|MNP)
      return 0
      ;;
    SV)
      ((${#sv_types[@]} >= 2))
      return
      ;;
    *)
      return 1
      ;;
  esac
}

multiallelic_possible() {
  local mode weight index

  if (( allelicity_pct_mode == 1 )); then
    (( ${pct_multiallelic:-0} > 0 )) || return 1
  else
    case "$allelicity_mode" in
      multiallelic)
        ;;
      mixed)
        ;;
      *)
        return 1
        ;;
    esac
  fi

  for (( index = 0; index < ${#variant_types[@]}; index++ )); do
    weight="${variant_weights[index]}"
    if (( weight > 0 )) && supports_multiallelic_type "${variant_types[index]}"; then
      return 0
    fi
  done

  return 1
}

validate_cross_constraints() {
  local base_genotype_total

  base_genotype_total=$(( $(get_genotype_weight hom_ref) + $(get_genotype_weight het) + $(get_genotype_weight hom_alt) + $(get_genotype_weight missing) ))

  if (( effective_pct_multiallelic > 0 )); then
    (( max_alt_alleles >= 2 )) || die "--max-alt-alleles must be >= 2 when multiallelic sites are enabled"
  fi

  if (( ${pct_genotype_12:-0} > 0 && effective_pct_multiallelic == 0 )); then
    die "--pct-genotype-12 requires multiallelic sites"
  fi

  if (( effective_pct_biallelic > 0 && base_genotype_total == 0 )); then
    die "Biallelic sites require at least one non-zero genotype percentage among hom-ref, het, hom-alt or missing"
  fi
}

compute_effective_allelicity() {
  if (( allelicity_pct_mode == 1 )); then
    effective_pct_biallelic="${pct_biallelic:-0}"
    effective_pct_multiallelic="${pct_multiallelic:-0}"
    if (( effective_pct_multiallelic > 0 )); then
      multiallelic_possible || die "Current variant/SV configuration does not allow the requested multiallelic percentage"
    fi
    return
  fi

  case "$allelicity_mode" in
    biallelic)
      effective_pct_biallelic=100
      effective_pct_multiallelic=0
      ;;
    multiallelic)
      multiallelic_possible || die "Current variant/SV configuration does not allow multiallelic sites"
      effective_pct_biallelic=0
      effective_pct_multiallelic=100
      ;;
    mixed)
      if multiallelic_possible; then
        effective_pct_biallelic=80
        effective_pct_multiallelic=20
      else
        effective_pct_biallelic=100
        effective_pct_multiallelic=0
      fi
      ;;
    *)
      die "Unsupported allelicity mode: ${allelicity_mode}"
      ;;
  esac
}

pick_weighted() {
  local __outvar="$1"
  shift
  local roll cumulative=0
  local item label weight

  next_random 100
  roll=$RAND_RESULT

  for item in "$@"; do
    label="${item%%:*}"
    weight="${item##*:}"
    cumulative=$(( cumulative + weight ))
    if (( roll < cumulative )); then
      printf -v "$__outvar" '%s' "$label"
      return
    fi
  done

  printf -v "$__outvar" '%s' "${1%%:*}"
}

next_random() {
  local modulus="$1"
  (( modulus >= 1 )) || die "Random modulus must be >= 1"
  rng_state=$(( (1103515245 * rng_state + 12345) & 2147483647 ))
  RAND_RESULT=$(( rng_state % modulus ))
}

random_base() {
  local __outvar="$1"
  next_random 4
  case "$RAND_RESULT" in
    0) printf -v "$__outvar" '%s' 'A' ;;
    1) printf -v "$__outvar" '%s' 'C' ;;
    2) printf -v "$__outvar" '%s' 'G' ;;
    *) printf -v "$__outvar" '%s' 'T' ;;
  esac
}

random_base_excluding() {
  local __outvar="$1"
  local forbidden="$2"
  local base
  while true; do
    random_base base
    if [[ "$base" != "$forbidden" ]]; then
      printf -v "$__outvar" '%s' "$base"
      return
    fi
  done
}

random_seq() {
  local __outvar="$1"
  local length="$2"
  local seq=""
  local index
  local base

  for (( index = 0; index < length; index++ )); do
    random_base base
    seq+="$base"
  done

  printf -v "$__outvar" '%s' "$seq"
}

random_seq_excluding() {
  local __outvar="$1"
  local length="$2"
  local forbidden="$3"
  local seq
  while true; do
    random_seq seq "$length"
    if [[ "$seq" != "$forbidden" ]]; then
      printf -v "$__outvar" '%s' "$seq"
      return
    fi
  done
}

pick_variant_type() {
  local __outvar="$1"
  local site_allelicity="$2"
  local -a weighted_items=()
  local index weight type

  for (( index = 0; index < ${#variant_types[@]}; index++ )); do
    type="${variant_types[index]}"
    weight="${variant_weights[index]}"
    (( weight > 0 )) || continue

    if [[ "$site_allelicity" == "multiallelic" ]] && ! supports_multiallelic_type "$type"; then
      continue
    fi

    weighted_items+=("${type}:${weight}")
  done

  ((${#weighted_items[@]} >= 1)) || die "No variant type is compatible with the requested allelicity"
  pick_weighted "$__outvar" "${weighted_items[@]}"
}

pick_sv_type() {
  local __outvar="$1"
  next_random "${#sv_types[@]}"
  printf -v "$__outvar" '%s' "${sv_types[RAND_RESULT]}"
}

pick_allelicity() {
  local __outvar="$1"
  pick_weighted "$__outvar" "biallelic:${effective_pct_biallelic}" "multiallelic:${effective_pct_multiallelic}"
}

max_alt_for_type() {
  local type="$1"
  case "$type" in
    SNP)
      printf '3\n'
      ;;
    SV)
      printf '%s\n' "${#sv_types[@]}"
      ;;
    *)
      printf '%s\n' "$max_alt_alleles"
      ;;
  esac
}

pick_alt_count() {
  local __outvar="$1"
  local type="$2"
  local max_for_type

  max_for_type="$(max_alt_for_type "$type")"
  (( max_for_type >= 2 )) || die "Variant type ${type} cannot support multiallelic output with current settings"

  if (( max_alt_alleles < max_for_type )); then
    max_for_type="$max_alt_alleles"
  fi

  next_random $(( max_for_type - 1 ))
  printf -v "$__outvar" '%s' $(( 2 + RAND_RESULT ))
}

join_by_comma() {
  local first=1
  local item
  for item in "$@"; do
    if (( first == 1 )); then
      printf '%s' "$item"
      first=0
    else
      printf ',%s' "$item"
    fi
  done
  printf '\n'
}

build_snp_site() {
  local __refvar="$1"
  local __altvar="$2"
  local __infovar="$3"
  local alt_count="$4"
  local site_ref
  local -a alts=()
  local site_alt

  random_base site_ref
  while ((${#alts[@]} < alt_count)); do
    random_base_excluding site_alt "$site_ref"
    contains_token "$site_alt" "${alts[@]}" || alts+=("$site_alt")
  done

  printf -v "$__refvar" '%s' "$site_ref"
  printf -v "$__altvar" '%s' "$(join_by_comma "${alts[@]}")"
  printf -v "$__infovar" '%s' '.'
}

build_mnp_site() {
  local __refvar="$1"
  local __altvar="$2"
  local __infovar="$3"
  local alt_count="$4"
  local length site_ref site_alt
  local -a alts=()

  next_random 3
  length=$(( 2 + RAND_RESULT ))
  random_seq site_ref "$length"

  while ((${#alts[@]} < alt_count)); do
    random_seq_excluding site_alt "$length" "$site_ref"
    contains_token "$site_alt" "${alts[@]}" || alts+=("$site_alt")
  done

  printf -v "$__refvar" '%s' "$site_ref"
  printf -v "$__altvar" '%s' "$(join_by_comma "${alts[@]}")"
  printf -v "$__infovar" '%s' '.'
}

build_indel_site() {
  local __refvar="$1"
  local __altvar="$2"
  local __infovar="$3"
  local alt_count="$4"
  local anchor mode
  local site_ref deleted_seq max_deleted deletion_len site_alt inserted_seq
  local -a alts=()
  local -a used_lengths=()

  random_base anchor
  next_random 2
  if (( RAND_RESULT == 0 )); then
    mode="insertion"
  else
    mode="deletion"
  fi

  if [[ "$mode" == "insertion" ]]; then
    site_ref="$anchor"
    while ((${#alts[@]} < alt_count)); do
      next_random 3
      random_seq inserted_seq $(( 1 + RAND_RESULT ))
      site_alt="${anchor}${inserted_seq}"
      contains_token "$site_alt" "${alts[@]}" || alts+=("$site_alt")
    done
  else
    next_random 3
    max_deleted=$(( alt_count + RAND_RESULT ))
    random_seq deleted_seq "$max_deleted"
    site_ref="${anchor}${deleted_seq}"
    while ((${#alts[@]} < alt_count)); do
      next_random "$max_deleted"
      deletion_len=$(( 1 + RAND_RESULT ))
      contains_token "$deletion_len" "${used_lengths[@]}" && continue
      used_lengths+=("$deletion_len")
      site_alt="${anchor}${deleted_seq:0:max_deleted-deletion_len}"
      alts+=("$site_alt")
    done
  fi

  printf -v "$__refvar" '%s' "$site_ref"
  printf -v "$__altvar" '%s' "$(join_by_comma "${alts[@]}")"
  printf -v "$__infovar" '%s' '.'
}

build_sv_site() {
  local __refvar="$1"
  local __altvar="$2"
  local __infovar="$3"
  local alt_count="$4"
  local site_ref site_info end size sv_type
  local -a alts=()
  local -a symbolic=()
  local token

  random_base site_ref
  end=$(( current_pos + 1 ))
  site_info="SVTYPE=SV;END=${end}"

  while ((${#alts[@]} < alt_count)); do
    pick_sv_type sv_type
    contains_token "$sv_type" "${alts[@]}" || alts+=("$sv_type")
  done

  if (( alt_count == 1 )); then
    case "${alts[0]}" in
      DEL|DUP|INV)
        next_random 451
        size=$(( 50 + RAND_RESULT ))
        end=$(( current_pos + size ))
        ;;
      INS)
        end="$current_pos"
        ;;
    esac
    site_info="SVTYPE=${alts[0]};END=${end}"
  else
    next_random 451
    size=$(( 50 + RAND_RESULT ))
    end=$(( current_pos + size ))
    site_info="SVTYPE=MIXED;END=${end}"
  fi

  for token in "${alts[@]}"; do
    symbolic+=("<${token}>")
  done

  printf -v "$__refvar" '%s' "$site_ref"
  printf -v "$__altvar" '%s' "$(join_by_comma "${symbolic[@]}")"
  printf -v "$__infovar" '%s' "$site_info"
}

pick_multiallelic_genotype() {
  local __outvar="$1"
  local alt_count="$2"
  local -a weighted_items=()
  local hom_ref_weight het_weight hom_alt_weight missing_weight g12_weight
  local choice a1 a2

  hom_ref_weight="$(get_genotype_weight hom_ref)"
  het_weight="$(get_genotype_weight het)"
  hom_alt_weight="$(get_genotype_weight hom_alt)"
  missing_weight="$(get_genotype_weight missing)"
  g12_weight="$(get_genotype_weight genotype_12)"

  weighted_items+=("hom_ref:${hom_ref_weight}")
  weighted_items+=("het:${het_weight}")
  weighted_items+=("hom_alt:${hom_alt_weight}")
  weighted_items+=("missing:${missing_weight}")
  if (( g12_weight > 0 )); then
    weighted_items+=("genotype_12:${g12_weight}")
  fi

  pick_weighted choice "${weighted_items[@]}"
  case "$choice" in
    hom_ref)
      printf -v "$__outvar" '%s' '0/0'
      ;;
    het)
      next_random "$alt_count"
      printf -v "$__outvar" '%s' "0/$(( 1 + RAND_RESULT ))"
      ;;
    hom_alt)
      next_random "$alt_count"
      a1=$(( 1 + RAND_RESULT ))
      printf -v "$__outvar" '%s' "${a1}/${a1}"
      ;;
    missing)
      printf -v "$__outvar" '%s' './.'
      ;;
    genotype_12)
      next_random "$alt_count"
      a1=$(( 1 + RAND_RESULT ))
      a2=$a1
      while (( a2 == a1 )); do
        next_random "$alt_count"
        a2=$(( 1 + RAND_RESULT ))
      done
      if (( a1 < a2 )); then
        printf -v "$__outvar" '%s' "${a1}/${a2}"
      else
        printf -v "$__outvar" '%s' "${a2}/${a1}"
      fi
      ;;
    *)
      die "Unsupported genotype class: ${choice}"
      ;;
  esac
}

pick_biallelic_genotype() {
  local __outvar="$1"
  local choice
  pick_weighted choice \
    "hom_ref:$(get_genotype_weight hom_ref)" \
    "het:$(get_genotype_weight het)" \
    "hom_alt:$(get_genotype_weight hom_alt)" \
    "missing:$(get_genotype_weight missing)"

  case "$choice" in
    hom_ref) printf -v "$__outvar" '%s' '0/0' ;;
    het) printf -v "$__outvar" '%s' '0/1' ;;
    hom_alt) printf -v "$__outvar" '%s' '1/1' ;;
    missing) printf -v "$__outvar" '%s' './.' ;;
    *) die "Unsupported genotype class: ${choice}" ;;
  esac
}

emit_header() {
  local sample_names=()
  local index
  local today

  today="$(date +%Y%m%d)"

  printf '##fileformat=VCFv4.2\n'
  printf '##fileDate=%s\n' "$today"
  printf '##source=%s\n' "$PROGRAM_NAME"
  printf '##contig=<ID=%s>\n' "$chrom"
  printf '##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the variant">\n'
  printf '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Structural variant type">\n'
  printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
  printf '##ALT=<ID=DEL,Description="Deletion">\n'
  printf '##ALT=<ID=DUP,Description="Duplication">\n'
  printf '##ALT=<ID=INV,Description="Inversion">\n'
  printf '##ALT=<ID=INS,Description="Insertion">\n'
  printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT'

  for (( index = 1; index <= samples; index++ )); do
    sample_names+=("${sample_prefix}${index}")
  done

  for index in "${sample_names[@]}"; do
    printf '\t%s' "$index"
  done
  printf '\n'
}

parse_args() {
  while (($# > 0)); do
    case "$1" in
      --samples)
        [[ $# -ge 2 ]] || die "--samples requires a value"
        samples="$2"
        shift 2
        ;;
      --sites)
        [[ $# -ge 2 ]] || die "--sites requires a value"
        sites="$2"
        shift 2
        ;;
      --output)
        [[ $# -ge 2 ]] || die "--output requires a value"
        output="$2"
        shift 2
        ;;
      --seed)
        [[ $# -ge 2 ]] || die "--seed requires a value"
        seed="$2"
        shift 2
        ;;
      --chrom)
        [[ $# -ge 2 ]] || die "--chrom requires a value"
        chrom="$2"
        shift 2
        ;;
      --start-pos)
        [[ $# -ge 2 ]] || die "--start-pos requires a value"
        start_pos="$2"
        shift 2
        ;;
      --sample-prefix)
        [[ $# -ge 2 ]] || die "--sample-prefix requires a value"
        sample_prefix="$2"
        shift 2
        ;;
      --variant-types)
        [[ $# -ge 2 ]] || die "--variant-types requires a value"
        variant_types_csv="$2"
        shift 2
        ;;
      --sv-types)
        [[ $# -ge 2 ]] || die "--sv-types requires a value"
        sv_types_csv="$2"
        shift 2
        ;;
      --allelicity)
        [[ $# -ge 2 ]] || die "--allelicity requires a value"
        allelicity_mode="$2"
        allelicity_mode_set=1
        shift 2
        ;;
      --max-alt-alleles)
        [[ $# -ge 2 ]] || die "--max-alt-alleles requires a value"
        max_alt_alleles="$2"
        shift 2
        ;;
      --pct-snp)
        [[ $# -ge 2 ]] || die "--pct-snp requires a value"
        pct_snp="$2"
        variant_pct_mode=1
        shift 2
        ;;
      --pct-indel)
        [[ $# -ge 2 ]] || die "--pct-indel requires a value"
        pct_indel="$2"
        variant_pct_mode=1
        shift 2
        ;;
      --pct-mnp)
        [[ $# -ge 2 ]] || die "--pct-mnp requires a value"
        pct_mnp="$2"
        variant_pct_mode=1
        shift 2
        ;;
      --pct-sv)
        [[ $# -ge 2 ]] || die "--pct-sv requires a value"
        pct_sv="$2"
        variant_pct_mode=1
        shift 2
        ;;
      --pct-hom-ref)
        [[ $# -ge 2 ]] || die "--pct-hom-ref requires a value"
        pct_hom_ref="$2"
        genotype_pct_mode=1
        shift 2
        ;;
      --pct-het)
        [[ $# -ge 2 ]] || die "--pct-het requires a value"
        pct_het="$2"
        genotype_pct_mode=1
        shift 2
        ;;
      --pct-hom-alt)
        [[ $# -ge 2 ]] || die "--pct-hom-alt requires a value"
        pct_hom_alt="$2"
        genotype_pct_mode=1
        shift 2
        ;;
      --pct-missing)
        [[ $# -ge 2 ]] || die "--pct-missing requires a value"
        pct_missing="$2"
        genotype_pct_mode=1
        shift 2
        ;;
      --pct-genotype-12)
        [[ $# -ge 2 ]] || die "--pct-genotype-12 requires a value"
        pct_genotype_12="$2"
        genotype_pct_mode=1
        shift 2
        ;;
      --pct-biallelic)
        [[ $# -ge 2 ]] || die "--pct-biallelic requires a value"
        pct_biallelic="$2"
        allelicity_pct_mode=1
        shift 2
        ;;
      --pct-multiallelic)
        [[ $# -ge 2 ]] || die "--pct-multiallelic requires a value"
        pct_multiallelic="$2"
        allelicity_pct_mode=1
        shift 2
        ;;
      --help|-h)
        usage
        exit 0
        ;;
      *)
        die "Unknown option: $1"
        ;;
    esac
  done
}

validate_scalar_inputs() {
  require_positive_int "$samples" "--samples"
  require_positive_int "$sites" "--sites"
  require_positive_int "$start_pos" "--start-pos"
  require_positive_int "$max_alt_alleles" "--max-alt-alleles"

  [[ -n "$chrom" ]] || die "--chrom cannot be empty"
  [[ -n "$sample_prefix" ]] || die "--sample-prefix cannot be empty"

  if [[ -n "$seed" ]]; then
    is_non_negative_int "$seed" || die "--seed must be a non-negative integer"
  fi

  if (( allelicity_mode_set == 1 )); then
    allelicity_mode="$(to_upper "$allelicity_mode")"
    case "$allelicity_mode" in
      BIALLELIC) allelicity_mode="biallelic" ;;
      MULTIALLELIC) allelicity_mode="multiallelic" ;;
      MIXED) allelicity_mode="mixed" ;;
      *) die "--allelicity must be one of: biallelic, multiallelic, mixed" ;;
    esac
  fi

  if (( variant_pct_mode == 1 )); then
    [[ -n "$pct_snp" ]] && require_percentage "$pct_snp" "--pct-snp"
    [[ -n "$pct_indel" ]] && require_percentage "$pct_indel" "--pct-indel"
    [[ -n "$pct_mnp" ]] && require_percentage "$pct_mnp" "--pct-mnp"
    [[ -n "$pct_sv" ]] && require_percentage "$pct_sv" "--pct-sv"
  fi

  if (( genotype_pct_mode == 1 )); then
    [[ -n "$pct_hom_ref" ]] && require_percentage "$pct_hom_ref" "--pct-hom-ref"
    [[ -n "$pct_het" ]] && require_percentage "$pct_het" "--pct-het"
    [[ -n "$pct_hom_alt" ]] && require_percentage "$pct_hom_alt" "--pct-hom-alt"
    [[ -n "$pct_missing" ]] && require_percentage "$pct_missing" "--pct-missing"
    [[ -n "$pct_genotype_12" ]] && require_percentage "$pct_genotype_12" "--pct-genotype-12"
  fi

  if (( allelicity_pct_mode == 1 )); then
    [[ -n "$pct_biallelic" ]] && require_percentage "$pct_biallelic" "--pct-biallelic"
    [[ -n "$pct_multiallelic" ]] && require_percentage "$pct_multiallelic" "--pct-multiallelic"
    (( allelicity_mode_set == 0 )) || die "--allelicity cannot be combined with --pct-biallelic/--pct-multiallelic"
  fi
}

main() {
  local site_index site_allelicity variant_type alt_count step
  local ref alt info genotype sample_index

  parse_args "$@"
  validate_scalar_inputs
  validate_percentage_totals
  validate_variant_types
  validate_sv_types
  configure_genotypes
  compute_effective_allelicity
  validate_cross_constraints

  if [[ -n "$seed" ]]; then
    rng_state="$seed"
  else
    rng_state=$(( $(date +%s) + $$ ))
  fi

  if [[ -n "$output" ]]; then
    exec > "$output"
  fi

  current_pos="$start_pos"

  emit_header

  for (( site_index = 1; site_index <= sites; site_index++ )); do
    if (( site_index > 1 )); then
      next_random 20
      step=$(( 1 + RAND_RESULT ))
      current_pos=$(( current_pos + step ))
    fi

    pick_allelicity site_allelicity
    pick_variant_type variant_type "$site_allelicity"

    if [[ "$site_allelicity" == "multiallelic" ]]; then
      pick_alt_count alt_count "$variant_type"
    else
      alt_count=1
    fi

    case "$variant_type" in
      SNP)
        build_snp_site ref alt info "$alt_count"
        ;;
      INDEL)
        build_indel_site ref alt info "$alt_count"
        ;;
      MNP)
        build_mnp_site ref alt info "$alt_count"
        ;;
      SV)
        build_sv_site ref alt info "$alt_count"
        ;;
      *)
        die "Unhandled variant type: ${variant_type}"
        ;;
    esac

    printf '%s\t%s\t.\t%s\t%s\t.\tPASS\t%s\tGT' "$chrom" "$current_pos" "$ref" "$alt" "$info"
    for (( sample_index = 1; sample_index <= samples; sample_index++ )); do
      if [[ "$site_allelicity" == "multiallelic" ]]; then
        pick_multiallelic_genotype genotype "$alt_count"
      else
        pick_biallelic_genotype genotype
      fi
      printf '\t%s' "$genotype"
    done
    printf '\n'
  done
}

main "$@"
