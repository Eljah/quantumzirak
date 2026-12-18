#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
for module in echo-study echo-next echo-tests echo-xeb echo-grid echo-time echo-sync echo-watch echo-records echo-scramble echo-decode echo-scale echo-learn echo-meter echo-range echo-sky echo-turn echo-rotor echo-axis echo-speed echo-sidere echo-ramsey echo-scan echo-update echo-residual echo-power echo-common echo-delay echo-pair
do
    (
        cd "$module"
        printf '\n%s\n' "$module"
        java -Xmx1g -Djava.util.concurrent.ForkJoinPool.common.parallelism=4 -jar "target/$module-1.0.jar"
        if [[ -f INPUTS.sha256 ]]; then sha256sum --check INPUTS.sha256; fi
        sha256sum --check CHECKSUMS.sha256
    )
done
