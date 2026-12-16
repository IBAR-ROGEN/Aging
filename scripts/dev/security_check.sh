#!/usr/bin/env bash
#
# Git Pre-Commit Security Hook - UK Biobank Data Protection
#
# Scans staged files for potential patient identifiers, UKB-specific patterns,
# and restricted genomic file formats (.vcf, .bed). Blocks commits that violate
# UK Biobank Data Usage Agreement (DUA) and ROGEN compliance policies.
#
# Usage: Run automatically via pre-commit hook, or manually:
#   ./scripts/dev/security_check.sh
#   ./scripts/security_check.sh   (compatibility wrapper)
#
# Install as pre-commit hook:
#   ./scripts/dev/install_pre_commit_hook.sh
#

set -e

RED='\033[0;31m'
YELLOW='\033[1;33m'
NC='\033[0m'

RESTRICTED_EXTENSIONS='\.(vcf|vcf\.gz|vcf\.bgz|bed|bed\.gz|bim|fam|bgen|parquet|rds|rdata|sas7bdat|dta)$'
GIT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null || pwd)"
ALLOWLIST_FILE="$GIT_ROOT/config/sensitive_extension_allowlist.txt"

is_extension_allowlisted() {
  local rel="$1"
  local line
  [ -f "$ALLOWLIST_FILE" ] || return 1
  while IFS= read -r line || [ -n "$line" ]; do
    line="${line#"${line%%[![:space:]]*}"}"
    line="${line%"${line##*[![:space:]]}"}"
    [ -z "$line" ] && continue
    case "$line" in
      \#*) continue ;;
    esac
    [ "$line" = "$rel" ] && return 0
  done < "$ALLOWLIST_FILE"
  return 1
}
# Token start, not a substring. test_ukb_integration.py must not match UKB_.
# UKB_Expected_Chunk and patient_id still match on BSD and GNU grep.
RESTRICTED_PATTERNS='(^|[^[:alnum:]_])(patient_id|UKB_)'

violations=0
staged_files=$(git diff --cached --name-only 2>/dev/null || true)

if [ -z "$staged_files" ]; then
  exit 0
fi

echo "Running UK Biobank security check on staged files..."
echo ""

# Check file names for restricted extensions
while IFS= read -r file; do
  [ -z "$file" ] && continue

  if echo "$file" | grep -qiE "$RESTRICTED_EXTENSIONS"; then
    if ! is_extension_allowlisted "$file"; then
      echo -e "${RED}BLOCKED:${NC} Staged file uses restricted format: $file"
      echo "  -> .vcf, .bed, .bim, .fam, .bgen, .parquet, .rds, .rdata, .sas7bdat, and .dta files are blocked unless the path is listed in config/sensitive_extension_allowlist.txt."
      violations=$((violations + 1))
      continue
    fi
  fi

  case "$file" in
    docs/*|README.md|pyproject.toml|*security_check*|*install_pre_commit*) continue ;;
    .github/workflows/*) continue ;;
    config/*|tests/fixtures/*|tests/test_config.py) continue ;;
    scripts/mock_ukb_generator.py|scripts/ukb/*) continue ;;
    scripts/ukb_mock_gen.py|scripts/ukb/mock_rap_folder.py) continue ;;
    tests/test_mock_clinical_csv.py|tests/test_package_imports.py|tests/test_ukb_mock_gen.py|tests/test_ukb_integration.py) continue ;;
    test_data/mock_clinical_data.csv) continue ;;
    notebooks/README.md|notebooks/05_ukb_exploration/*) continue ;;
    scripts/ukb_la_snp_lookup.py|scripts/compare_af_gnomad.py|scripts/run_integration.py) continue ;;
    scripts/figures/plot_af_comparison.py) continue ;;
    src/rogen_aging/integration/*|src/rogen_aging/ukb/*|src/rogen_aging/ukb_integration/*|src/rogen_aging/cli/*) continue ;;
  esac

  if git show ":$file" 2>/dev/null | grep -aqiE "$RESTRICTED_PATTERNS"; then
    echo -e "${RED}BLOCKED:${NC} Staged file contains sensitive pattern: $file"
    echo "  -> Found 'patient_id', 'UKB_', or similar. Remove before committing."
    violations=$((violations + 1))
  fi
done <<< "$staged_files"

project_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
scan_log="$(mktemp)"
set +e
uv run --project "$project_root" python -m rogen_aging.privacy.repo_policy staged --root "$GIT_ROOT" >"$scan_log"
scan_rc=$?
set -e
if [ "$scan_rc" -ne 0 ]; then
  if [ -s "$scan_log" ]; then
    while IFS= read -r line; do
      [ -z "$line" ] && continue
      echo -e "${RED}BLOCKED:${NC} $line"
      violations=$((violations + 1))
    done <"$scan_log"
  else
    echo -e "${RED}BLOCKED:${NC} UKB policy scan failed to run."
    violations=$((violations + 1))
  fi
fi
rm -f "$scan_log"

if [ $violations -gt 0 ]; then
  echo ""
  echo -e "${YELLOW}========================================${NC}"
  echo -e "${YELLOW}  UK BIOBANK DATA SECURITY WARNING${NC}"
  echo -e "${YELLOW}========================================${NC}"
  echo ""
  echo "Your commit was BLOCKED to prevent accidental exposure of restricted data."
  echo ""
  echo "UK Biobank Data Usage Agreement prohibits committing:"
  echo "  - Participant IDs (EIDs) or patient identifiers"
  echo "  - UKB-specific column names or paths"
  echo "  - Raw genomic files (.vcf, .bed) that may contain individual-level data"
  echo ""
  echo "Keep sensitive data in the git-ignored data/ directory."
  echo "See docs/UKB_COMPLIANCE_AUDITOR.md for compliance details."
  echo ""
  exit 1
fi

exit 0
