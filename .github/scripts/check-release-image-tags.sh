#!/usr/bin/env bash
set -euo pipefail

check_absent() {
  local registry="$1" token_url="$2" service="$3" repo="$4" credentials="$5"
  local image="${registry}/${repo}:${VERSION}" token response status
  local accept="application/vnd.oci.image.index.v1+json, application/vnd.oci.image.manifest.v1+json"
  accept+=", application/vnd.docker.distribution.manifest.list.v2+json, application/vnd.docker.distribution.manifest.v2+json"
  if ! token="$(curl -fsS --max-time 30 --retry 3 --retry-max-time 30 --get --user "${credentials}" \
    --data-urlencode "service=${service}" --data-urlencode "scope=repository:${repo}:pull" \
    "${token_url}" | jq -er '.token | strings | select(length > 0)')"; then
    echo "::error::Could not get a registry token to check ${image}"
    exit 1
  fi
  if ! response="$(curl -sS --max-time 30 -w '\n%{http_code}' \
    -H "Authorization: Bearer ${token}" -H "Accept: ${accept}" \
    "https://${registry}/v2/${repo}/manifests/${VERSION}")"; then
    echo "::error::Could not check whether ${image} exists"
    exit 1
  fi
  status="${response##*$'\n'}"
  if [[ "${status}" == 200 ]]; then
    echo "::error::${image} already exists; refusing to overwrite a release image"
    exit 1
  fi
  if [[ "${status}" != 404 ]] || ! jq -e \
    '.errors | length > 0 and all(.[]; .code == "MANIFEST_UNKNOWN" or .code == "NAME_UNKNOWN")' \
    <<< "${response%$'\n'*}" >/dev/null; then
    echo "::error::Could not confirm that ${image} is absent (HTTP ${status})"
    exit 1
  fi
}

for image in "$@"; do
  check_absent registry-1.docker.io https://auth.docker.io/token registry.docker.io \
    "${NAMESPACE}/${image}" "${DOCKERHUB_USERNAME}:${DOCKERHUB_TOKEN}"
  check_absent ghcr.io https://ghcr.io/token ghcr.io \
    "${GITHUB_REPOSITORY_OWNER,,}/${image}" "${GITHUB_ACTOR}:${GH_TOKEN}"
done
