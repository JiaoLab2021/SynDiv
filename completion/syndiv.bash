# Bash completion for SynDiv: commands, option names, -x presets, files elsewhere.

_SynDiv_completion()
{
    local cur="${COMP_WORDS[COMP_CWORD]}" options
    COMPREPLY=()
    if [[ $COMP_CWORD -eq 1 ]]; then
        COMPREPLY=($(compgen -W 'cal window -h --help -H --advanced --version' -- "$cur"))
        return
    fi
    if [[ ${COMP_WORDS[1]} == cal && ( ${COMP_WORDS[COMP_CWORD-1]} == -x || ${COMP_WORDS[COMP_CWORD-1]} == --preset ) ]]; then
        COMPREPLY=($(compgen -W 'asm5 asm10 asm20' -- "$cur"))
        return
    fi
    [[ $cur == -* ]] || return
    case ${COMP_WORDS[1]} in
        cal)    options='-r --reference -g --genomes --groups --whole --skip -p --prefix -k --kmer -w --window -x --preset -z --zdrop -K --batch --min_freq --max_occ --ins --win_size --win_step
                         --min_iden --whole_cov --max_tests --max_pairs --win_flank -t --threads --resume -d --debug -h --help -H --advanced' ;;
        window) options='-i --input -o --output --win_size --win_step -h --help' ;;
    esac
    COMPREPLY=($(compgen -W "$options" -- "$cur"))
}

complete -o default -F _SynDiv_completion SynDiv syndiv
