#!/usr/bin/env bash
# Activate inside the step so Pixi can replace PATH on Windows.
exec pixi run --locked --environment "${PIXI_ENVIRONMENT:?}" -- "$BASH" -eo pipefail "$@"
