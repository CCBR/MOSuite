#!/usr/bin/env bash
# Trigger-rate eval for this skill using the GitHub Copilot CLI.
# Each query runs RUNS times in a throwaway repo containing only this skill,
# with shell/write tools denied so nothing can act on real PRs.
#
# Usage: evals/run_trigger_evals.sh [queries.json] [runs]
# Env:   MODEL=<model> to pin a model; THRESHOLD (default 0.5)
set -euo pipefail

skill_dir="$(cd "$(dirname "$0")/.." && pwd)"
skill_name="$(basename "$skill_dir")"
queries="${1:-$skill_dir/evals/trigger_queries.json}"
runs="${2:-3}"
threshold="${THRESHOLD:-0.5}"

sandbox="$(mktemp -d)"
trap 'rm -rf "$sandbox"' EXIT
mkdir -p "$sandbox/.github/skills"
cp -R "$skill_dir" "$sandbox/.github/skills/"
git -C "$sandbox" init -q

model_args=()
[[ -n "${MODEL:-}" ]] && model_args=(--model "$MODEL")

triggered() {
  (cd "$sandbox" && copilot -p "$1" --output-format json \
    --allow-all-tools --deny-tool shell --deny-tool write \
    --no-ask-user --no-custom-instructions --disable-builtin-mcps \
    ${model_args[@]+"${model_args[@]}"} 2>/dev/null) |
    jq -e --arg s "$skill_name" -s \
      'any(.[]; .type == "tool.execution_start"
                and .data.toolName == "skill"
                and .data.arguments.skill == $s)' >/dev/null
}

pass=0
total=0
results="[]"
while IFS= read -r row; do
  query="$(jq -r '.query' <<<"$row")"
  expected="$(jq -r '.should_trigger' <<<"$row")"
  hits=0
  for ((i = 0; i < runs; i++)); do
    triggered "$query" && hits=$((hits + 1))
  done
  rate="$(awk -v h="$hits" -v r="$runs" 'BEGIN { printf "%.2f", h / r }')"
  if [[ "$expected" == "true" ]]; then
    ok="$(awk -v x="$rate" -v t="$threshold" 'BEGIN { print (x > t) ? "true" : "false" }')"
  else
    ok="$(awk -v x="$rate" -v t="$threshold" 'BEGIN { print (x < t) ? "true" : "false" }')"
  fi
  total=$((total + 1))
  [[ "$ok" == "true" ]] && pass=$((pass + 1))
  printf '%-4s rate=%s expect=%-5s %s\n' "$([[ $ok == true ]] && echo PASS || echo FAIL)" "$rate" "$expected" "$query"
  results="$(jq --arg q "$query" --argjson e "$expected" --argjson r "$rate" --argjson p "$ok" \
    '. + [{query: $q, should_trigger: $e, trigger_rate: $r, pass: $p}]' <<<"$results")"
done < <(jq -c '.[]' "$queries")

echo "$pass/$total passed"
jq . <<<"$results" >"${RESULTS_FILE:-/dev/null}"
