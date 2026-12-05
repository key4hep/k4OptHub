#!/bin/bash
# Set up the environment every study of k4OptHub runs in.
#
#   source setup.sh
#
# Sources the pinned Key4hep release (unless a stack is already active), creates a CVMFS-aware
# virtual environment on top of it, and installs the pinned k4opt and the development tools.
# The pins are what the studies are validated with:
#
#   KEY4HEP_VERSION   the Key4hep release (default below); a dated nightly works too
#   requirements.txt  the k4opt commit and the development tools
#
# To develop k4opt and k4OptHub together, point K4OPT_SOURCE at a k4Opt checkout: it is then
# installed editable instead of the pinned commit (and the provenance of every run says so).

K4OPTHUB_REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export K4OPTHUB_REPO
KEY4HEP_VERSION="${KEY4HEP_VERSION:-2026-04-08}"

if [ -z "${KEY4HEP_STACK:-}" ]; then
    if [ -d "/cvmfs/sw.hsf.org/key4hep/releases/${KEY4HEP_VERSION}" ]; then
        source /cvmfs/sw.hsf.org/key4hep/setup.sh -r "${KEY4HEP_VERSION}"
    else
        source /cvmfs/sw-nightlies.hsf.org/key4hep/setup.sh --spack -r "${KEY4HEP_VERSION}"
    fi
    if [ -z "${KEY4HEP_STACK:-}" ]; then
        echo "❌ Sourcing the Key4hep stack ${KEY4HEP_VERSION} failed."
        return 1
    fi
fi
# a stack that was active before must be the one asked for: the studies are validated with it
case "${KEY4HEP_STACK}" in
    */"${KEY4HEP_VERSION}"/*) ;;
    *)
        echo "❌ Key4hep ${KEY4HEP_VERSION} is asked for, but another stack is active:"
        echo "   ${KEY4HEP_STACK}"
        echo "   Open a new shell, or set KEY4HEP_VERSION to the active release."
        return 1
        ;;
esac

# Python virtual environment layered on the CVMFS stack (as k4Opt's setup.sh)
mkdir -p ~/.local/bin
export PATH=~/.local/bin:"${PATH}"
if [ ! -f ~/.local/bin/cvmfs-venv ]; then
    curl -fsL https://raw.githubusercontent.com/jbeirer/cvmfs-venv/main/cvmfs-venv.sh -o ~/.local/bin/cvmfs-venv || {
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
if [ -n "${K4OPT_SOURCE:-}" ]; then
    grep -v '^k4opt @' "${K4OPTHUB_REPO}/requirements.txt" > "${K4OPTHUB_REPO}/py-venv/requirements-dev.txt"
    pip install --quiet --no-dependencies --ignore-installed \
        -r "${K4OPTHUB_REPO}/py-venv/requirements-dev.txt" || return 1
    pip uninstall --quiet --yes k4opt > /dev/null 2>&1  # the pinned copy would shadow it
    pip install --quiet --no-build-isolation --no-deps -e "${K4OPT_SOURCE}" || return 1
    echo "ℹ️  k4opt from ${K4OPT_SOURCE} (editable), not the pinned commit."
else
    pip install --quiet --no-build-isolation --no-dependencies --ignore-installed \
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
