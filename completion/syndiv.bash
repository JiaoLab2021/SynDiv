# Bash completion for SynDiv, SynDiv_p, genome2SynDiv_config and SynDiv_c: commands, option names, --mode values, files elsewhere.

_SynDiv_c_completion()
{
    local cur="${COMP_WORDS[COMP_CWORD]}" options
    COMPREPLY=()
    if [[ $COMP_CWORD -eq 1 ]]; then
        COMPREPLY=($(compgen -W 'multiinter coor no_syn cal window Fst -h --help --version' -- "$cur"))
        return
    fi
    [[ $cur == -* ]] || return
    case ${COMP_WORDS[1]} in
        multiinter) options='-i --inputs -n --names -o --output --debug -h --help' ;;
        coor)       options='-s --syn -i --inputs -n --names -o --output -t --threads --debug -h --help' ;;
        no_syn)     options='--coor --lengths -n --names -o --output --debug -h --help' ;;
        cal)        options='-r --reference --coor --no_syn --syri_outs --aligns -n --names -o --output -t --threads --buffer --fast --debug -h --help' ;;
        window)     options='-r --reference -i --input -o --output -w --window -s --step -h --help' ;;
        Fst)        options='-c --cal -o --output -h --help' ;;
    esac
    COMPREPLY=($(compgen -W "$options" -- "$cur"))
}

_SynDiv_completion()
{
    local cur="${COMP_WORDS[COMP_CWORD]}"
    COMPREPLY=()
    if [[ ${COMP_WORDS[COMP_CWORD-1]} == --mode ]]; then
        COMPREPLY=($(compgen -W 'normal fast' -- "$cur"))
    elif [[ $cur == -* ]]; then
        COMPREPLY=($(compgen -W '-r --reference -c --config --synRatio --nosynRatio --mode --buffer --window --step --jobs --threads --dir --prefix --debug -h --help --version' -- "$cur"))
    fi
}

_SynDiv_p_completion()
{
    local cur="${COMP_WORDS[COMP_CWORD]}"
    COMPREPLY=()
    [[ $cur == -* ]] && COMPREPLY=($(compgen -W '-i --input -c --config --synRatio --nosynRatio --jobs --threads --dir --prefix --debug -h --help --version' -- "$cur"))
}

_genome2SynDiv_config_completion()
{
    local cur="${COMP_WORDS[COMP_CWORD]}"
    COMPREPLY=()
    [[ $cur == -* ]] && COMPREPLY=($(compgen -W '-r --refgenome -c --config -o --out --jobs --threads -h --help --version' -- "$cur"))
}

complete -o default -F _SynDiv_c_completion SynDiv_c
complete -o default -F _SynDiv_completion SynDiv SynDiv.py SynDiv_change
complete -o default -F _SynDiv_p_completion SynDiv_p SynDiv_p.py
complete -o default -F _genome2SynDiv_config_completion genome2SynDiv_config genome2SynDiv_config.py
