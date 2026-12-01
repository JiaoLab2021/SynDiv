if [ -n "${BASH_VERSION:-}" ] && [ -f "${CONDA_PREFIX:-}/bin/completion/syndiv.bash" ]; then
    source "${CONDA_PREFIX:-}/bin/completion/syndiv.bash"
fi
