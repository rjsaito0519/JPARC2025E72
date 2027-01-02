#!/usr/bin/env bash
# Source this file in Bash. No installation, build or configuration writes.
if [[ ${BASH_SOURCE[0]} == "$0" ]]; then
    echo "Use source setup.sh in Bash" >&2
    exit 2
fi

_e72_setup_environment() {
    local root entry
    root=$(CDPATH= cd -P -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P) || return 1
    if [[ ! -d $root/python/e72 || ! -f $root/bin/check_environment ]]; then
        echo "Incomplete myanalysis checkout: $root" >&2
        return 1
    fi
    case ":${PATH-}:" in
        *":$root/bin:"*) ;;
        *) export PATH="$root/bin${PATH:+:$PATH}" ;;
    esac
    # Keep legacy common.lib available during the package migration.
    for entry in "$root" "$root/python"; do
        case ":${PYTHONPATH-}:" in
            *":$entry:"*) ;;
            *) export PYTHONPATH="$entry${PYTHONPATH:+:$PYTHONPATH}" ;;
        esac
    done
}

if ! _e72_setup_environment; then
    unset -f _e72_setup_environment
    return 1
fi
unset -f _e72_setup_environment
