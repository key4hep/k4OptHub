#!/bin/bash
# Set up the environment every study of k4OptHub runs in.
#
#   source setup.sh
#
# Sources the Key4hep stack (unless one is already active), creates a CVMFS-aware virtual
# environment on top of it, and installs the pinned k4opt and the development tools.
#
# The stack is Key4hep's current build: the LCG nightly view (devkey-head) on AlmaLinux 9 and 10.
# Its weekday slot holds a new build every week, so it cannot be pinned; every run records the
# build it ran on, and the CI checks the studies against the current build every night. To use
# another stack (a weekday's build), source it before this script.
#
#   requirements.txt  the k4opt commit and the development tools the studies are validated with
#
# To develop k4opt and k4OptHub together, point K4OPT_SOURCE at a k4Opt checkout: it is then
# installed editable instead of the pinned commit (and the provenance of every run says so).

K4OPTHUB_REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export K4OPTHUB_REPO

if [ -z "${KEY4HEP_STACK:-}" ]; then
    # The stack's own setup only advertises its other variants: its output is shown when it fails.
    _stack_log="$(mktemp)"
    source /cvmfs/sw-nightlies.hsf.org/key4hep/setup.sh > "${_stack_log}"
    if [ -z "${KEY4HEP_STACK:-}" ]; then
        cat "${_stack_log}"
        rm -f "${_stack_log}"
        unset _stack_log
        echo "❌ Sourcing the Key4hep stack failed."
        return 1
    fi
    rm -f "${_stack_log}"
    unset _stack_log
fi

# Python virtual environment layered on the CVMFS stack (as k4Opt's setup.sh)
mkdir -p ~/.local/bin
export PATH=~/.local/bin:"${PATH}"
if [ ! -f ~/.local/bin/cvmfs-venv ]; then
    curl -fsSL --retry 5 --retry-all-errors https://raw.githubusercontent.com/jbeirer/cvmfs-venv/main/cvmfs-venv.sh -o ~/.local/bin/cvmfs-venv || {
        rm -f ~/.local/bin/cvmfs-venv
        echo "❌ Could not download cvmfs-venv."
        return 1
    }
    chmod +x ~/.local/bin/cvmfs-venv
fi
# the venv is made on one stack; made on another, it is made anew
if [ -d "${K4OPTHUB_REPO}/py-venv" ] \
    && [ "$(cat "${K4OPTHUB_REPO}/py-venv/.key4hep-stack" 2>/dev/null)" != "${KEY4HEP_STACK}" ]; then
    echo "🔄 py-venv was made on another Key4hep stack: making it anew."
    [ "${VIRTUAL_ENV:-}" = "${K4OPTHUB_REPO}/py-venv" ] && deactivate
    rm -rf "${K4OPTHUB_REPO}/py-venv"
fi
if [ ! -d "${K4OPTHUB_REPO}/py-venv" ]; then
    cvmfs-venv "${K4OPTHUB_REPO}/py-venv" || return 1
    echo "${KEY4HEP_STACK}" > "${K4OPTHUB_REPO}/py-venv/.key4hep-stack"
fi
if [ "${VIRTUAL_ENV:-}" != "${K4OPTHUB_REPO}/py-venv" ]; then
    . "${K4OPTHUB_REPO}/py-venv/bin/activate" || return 1
fi

# Dependencies are never resolved by pip: they come from the Key4hep stack (numpy, scipy,
# podio, ...), and resolving them would make pip parse the metadata of every installed package.
# k4opt is built with the stack's setuptools, whose plugins (pbr) warn about their own
# deprecations at every build: PYTHONWARNINGS keeps those out of the terminal, errors still show.
if [ -n "${K4OPT_SOURCE:-}" ]; then
    grep -v '^k4opt @' "${K4OPTHUB_REPO}/requirements.txt" > "${K4OPTHUB_REPO}/py-venv/requirements-dev.txt"
    pip install --quiet --no-dependencies --ignore-installed \
        -r "${K4OPTHUB_REPO}/py-venv/requirements-dev.txt" || return 1
    pip uninstall --quiet --yes k4opt > /dev/null 2>&1  # the pinned copy would shadow it
    PYTHONWARNINGS=ignore pip install --quiet --no-build-isolation --no-deps -e "${K4OPT_SOURCE}" || return 1
    echo "ℹ️  k4opt from ${K4OPT_SOURCE} (editable), not the pinned commit."
else
    PYTHONWARNINGS=ignore pip install --quiet --no-build-isolation --no-dependencies --ignore-installed \
        -r "${K4OPTHUB_REPO}/requirements.txt" || return 1
fi

if [ -z "${CI:-}" ]; then
    (cd "${K4OPTHUB_REPO}" && python -m pre_commit install --install-hooks > /dev/null) \
        || echo "⚠️  Could not install the pre-commit hooks; run 'python -m pre_commit install'."
fi

if [ -z "${K4GEO:-}" ] || [ ! -d "${K4GEO}" ]; then
    echo "⚠️  \$K4GEO='${K4GEO:-}' does not exist in this stack: geometries will not resolve."
fi
echo "✅ k4OptHub environment ready:"
echo "   Key4hep  ${KEY4HEP_STACK}"
echo "   k4opt    $(python -c 'import k4opt, os; print(os.path.dirname(k4opt.__file__))')"
echo "   K4GEO    ${K4GEO:-unset}"
