#!/bin/bash

source activate go_fetch

python3  ~/apps/go_fetch/go_fetch.py \
            --taxonomy 1497510 \
            --target chloroplast \
            --db refseq \
            --min 1  \
            --max 5 \
            --output go_fetch_1497510_chloroplast \
            --getorganelle \
            --email o.william.white@gmail.com \
            --api d1a5c426985fc0e758eb07d36bf15890df08 \
            --overwrite