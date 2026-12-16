#!/bin/bash
curl -sL --max-time 30 https://data.gtdb.ecogenomic.org/releases/release220/220.0/ | grep -oE 'href="[^"]+"' | grep -Ei 'metadata|tar|taxonomy' | head -n 40