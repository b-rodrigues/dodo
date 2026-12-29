//! Zero-dependency shell completion generators for Bash, Zsh, and Fish.

use clap::ValueEnum;

use crate::help::all_topic_names;

#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum Shell {
    Bash,
    Zsh,
    Fish,
}

const SUBCOMMANDS: &[&str] = &["init", "run", "repl", "pkg", "help", "completions"];

const INIT_FLAGS: &[&str] = &["--project", "--name", "--force", "--no-color", "--help"];
const RUN_FLAGS: &[&str] = &[
    "--execute",
    "-e",
    "--config",
    "--workdir",
    "--ignore-cd",
    "--username",
    "--quiet",
    "-q",
    "--stata-version",
    "--allow-gui-noop",
    "--sandbox",
    "--max-obs",
    "--max-loop-iters",
    "--timeout-secs",
    "--timing",
    "--log",
    "--log-file",
    "--log-append",
    "--no-log",
    "--no-profile",
    "--no-color",
    "--help",
];
const REPL_FLAGS: &[&str] = &[
    "--config",
    "--workdir",
    "--stata-version",
    "--allow-gui-noop",
    "--sandbox",
    "--framed",
    "--no-banner",
    "--no-color",
    "--no-profile",
    "--timing",
    "--execute",
    "-e",
    "--history",
    "--help",
];
const PKG_FLAGS: &[&str] = &["--config", "--force", "--no-color", "--help"];
const HELP_FLAGS: &[&str] = &["--open", "--list", "-l", "--search", "-s", "--no-color", "--help"];

pub fn generate(shell: Shell) -> String {
    let topics = all_topic_names().join(" ");
    match shell {
        Shell::Bash => generate_bash(&topics),
        Shell::Zsh => generate_zsh(&topics),
        Shell::Fish => generate_fish(),
    }
}

fn generate_bash(topics: &str) -> String {
    let subcommands = SUBCOMMANDS.join(" ");
    let init_flags = INIT_FLAGS.join(" ");
    let run_flags = RUN_FLAGS.join(" ");
    let repl_flags = REPL_FLAGS.join(" ");
    let pkg_flags = PKG_FLAGS.join(" ");
    let help_flags = HELP_FLAGS.join(" ");

    format!(
        r#"_dodo_completions() {{
    local cur prev words cword
    if declare -F _init_completion >/dev/null 2>&1; then
        _init_completion || return
    else
        cur="${{COMP_WORDS[COMP_CWORD]}}"
        prev="${{COMP_WORDS[COMP_CWORD-1]}}"
        words=("${{COMP_WORDS[@]}}")
        cword=$COMP_CWORD
    fi

    local subcmd=""
    local subcmd_idx=0
    local i
    for ((i=1; i<cword; i++)); do
        case "${{words[i]}}" in
            -e|--execute|--config|--workdir|--username|--stata-version|--max-obs|--max-loop-iters|--timeout-secs|--log-file|--name|--history|--search|-s)
                ((i++))
                ;;
            -*)
                ;;
            *)
                subcmd="${{words[i]}}"
                subcmd_idx=$i
                break
                ;;
        esac
    done

    case "$prev" in
        --config|--history|--log-file)
            COMPREPLY=( $(compgen -f -- "$cur") )
            return
            ;;
        --workdir)
            COMPREPLY=( $(compgen -d -- "$cur") )
            return
            ;;
        --stata-version)
            COMPREPLY=( $(compgen -W "19" -- "$cur") )
            return
            ;;
    esac

    if [[ -z "$subcmd" ]]; then
        if [[ "$cur" == -* ]]; then
            COMPREPLY=( $(compgen -W "-e --execute --no-color --help -h --version -V" -- "$cur") )
        else
            COMPREPLY=( $(compgen -W "{subcommands}" -- "$cur") )
        fi
        return
    fi

    case "$subcmd" in
        init)
            if [[ "$cur" == -* ]]; then
                COMPREPLY=( $(compgen -W "{init_flags}" -- "$cur") )
            else
                COMPREPLY=( $(compgen -d -- "$cur") )
            fi
            ;;
        run)
            if [[ "$cur" == -* ]]; then
                COMPREPLY=( $(compgen -W "{run_flags}" -- "$cur") )
            else
                COMPREPLY=( $(compgen -f -X '!*.do' -- "$cur") $(compgen -d -- "$cur") )
            fi
            ;;
        repl)
            COMPREPLY=( $(compgen -W "{repl_flags}" -- "$cur") )
            ;;
        pkg)
            local pkg_sub=""
            for ((i=subcmd_idx+1; i<cword; i++)); do
                if [[ "${{words[i]}}" == "list" || "${{words[i]}}" == "sync" ]]; then
                    pkg_sub="${{words[i]}}"
                    break
                fi
            done
            if [[ -z "$pkg_sub" && "$cur" != -* ]]; then
                COMPREPLY=( $(compgen -W "list sync" -- "$cur") )
            else
                COMPREPLY=( $(compgen -W "{pkg_flags}" -- "$cur") )
            fi
            ;;
        help)
            if [[ "$cur" == -* ]]; then
                COMPREPLY=( $(compgen -W "{help_flags}" -- "$cur") )
            else
                COMPREPLY=( $(compgen -W "{topics}" -- "$cur") )
            fi
            ;;
        completions)
            COMPREPLY=( $(compgen -W "bash zsh fish" -- "$cur") )
            ;;
    esac
}}

complete -F _dodo_completions dodo
"#
    )
}

fn generate_zsh(topics: &str) -> String {
    format!(
        r#"#compdef dodo

_dodo() {{
    local -a commands topics shells
    commands=(
        'init:Scaffold a new Dodo Stata project with dodo-config.toml'
        'run:Run a Stata do-file or inline snippet non-interactively'
        'repl:Start an interactive Stata REPL session'
        'pkg:Manage community packages declared in dodo-config.toml'
        'help:Show Dodo syntax and official Stata 19 manual URL'
        'completions:Generate shell completion scripts (bash, zsh, fish)'
    )
    topics=({topics})
    shells=(bash zsh fish)

    _arguments -C \
        '(-e --execute)'{{-e,--execute}}'[Execute inline Stata code]:code:' \
        '--no-color[Disable ANSI colors]' \
        '(-h --help)'{{-h,--help}}'[Print help]' \
        '(-V --version)'{{-V,--version}}'[Print version]' \
        '1:command:->cmd' \
        '*::args:->args'

    case "$state" in
        cmd)
            _describe -t commands 'dodo command' commands
            ;;
        args)
            case "${{words[1]}}" in
                init)
                    _arguments \
                        '--project[Initialize a project directory]' \
                        '--name[Project name]:name:' \
                        '--force[Overwrite existing files]' \
                        '--no-color[Disable ANSI colors]' \
                        '*:directory:_files -/'
                    ;;
                run)
                    _arguments \
                        '(-e --execute)'{{-e,--execute}}'[Execute inline Stata code]:code:' \
                        '--config[Explicit path to dodo-config.toml]:file:_files -g "*.toml"' \
                        '--workdir[Working directory]:directory:_files -/' \
                        '--ignore-cd[Ignore cd commands]' \
                        '--username[Value returned by c(username)]:username:' \
                        '(-q --quiet)'{{-q,--quiet}}'[Suppress command output]' \
                        '--stata-version[Emulated Stata version]:version:(19)' \
                        '--allow-gui-noop[Treat GUI/plotting commands as no-ops]' \
                        '--sandbox[Restrict file access to --workdir]' \
                        '--max-obs[Maximum number of observations]:obs:' \
                        '--max-loop-iters[Maximum iterations for while loops]:iters:' \
                        '--timeout-secs[Wall-clock timeout in seconds]:secs:' \
                        '--timing[Print total elapsed execution time]' \
                        '--log[Tee plain-text transcript to <script>.log]' \
                        '--log-file[Tee plain-text transcript to explicit file]:file:_files' \
                        '--log-append[Append to tee log instead of overwriting]' \
                        '--no-log[Disable tee logging even if enabled in config]' \
                        '--no-profile[Skip automatic profile.do startup loading]' \
                        '--no-color[Disable ANSI colors]' \
                        '*:script:_files -g "*.do"'
                    ;;
                repl)
                    _arguments \
                        '--config[Explicit path to dodo-config.toml]:file:_files -g "*.toml"' \
                        '--workdir[Working directory]:directory:_files -/' \
                        '--stata-version[Emulated Stata version]:version:(19)' \
                        '--allow-gui-noop[Treat GUI/plotting commands as no-ops]' \
                        '--sandbox[Restrict file access to --workdir]' \
                        '--framed[Use framed protocol for programmatic clients]' \
                        '--no-banner[Suppress startup banner]' \
                        '--no-color[Disable ANSI colors and syntax highlighting]' \
                        '--no-profile[Skip automatic profile.do startup loading]' \
                        '--timing[Show elapsed time after each command]' \
                        '(-e --execute)'{{-e,--execute}}'[Run initial snippet before interactive prompt]:code:' \
                        '--history[Custom history file path]:file:_files'
                    ;;
                pkg)
                    local -a pkg_cmds
                    pkg_cmds=(
                        'list:List community packages declared in dodo-config.toml'
                        'sync:Download/verify enabled community packages'
                    )
                    _arguments -C \
                        '1:action:->pkg_cmd' \
                        '*::pkg_args:->pkg_args'
                    case "$state" in
                        pkg_cmd)
                            _describe -t pkg_cmds 'pkg action' pkg_cmds
                            ;;
                        pkg_args)
                            _arguments \
                                '--config[Explicit path to dodo-config.toml]:file:_files -g "*.toml"' \
                                '--force[Re-download cached packages]' \
                                '--no-color[Disable ANSI colors]'
                            ;;
                    esac
                    ;;
                help)
                    _arguments \
                        '--open[Open official Stata manual page in browser]' \
                        '(-l --list)'{{-l,--list}}'[List all built-in help topics]' \
                        '(-s --search)'{{-s,--search}}'[Search built-in help entries]:query:' \
                        '--no-color[Disable ANSI colors]' \
                        '1:topic:compadd -a topics'
                    ;;
                completions)
                    _arguments '1:shell:compadd -a shells'
                    ;;
            esac
            ;;
    esac
}}

compdef _dodo dodo
"#
    )
}

fn generate_fish() -> String {
    let mut out = String::from(
        r#"# Fish completions for dodo
complete -c dodo -f

# Top-level commands
complete -c dodo -n __fish_use_subcommand -s e -l execute -x -d 'Execute inline Stata code'
complete -c dodo -n __fish_use_subcommand -l no-color -d 'Disable ANSI colors'
complete -c dodo -n __fish_use_subcommand -a init -d 'Scaffold a new Dodo Stata project'
complete -c dodo -n __fish_use_subcommand -a run -d 'Run a Stata do-file or inline snippet'
complete -c dodo -n __fish_use_subcommand -a repl -d 'Start an interactive Stata REPL session'
complete -c dodo -n __fish_use_subcommand -a pkg -d 'Manage community packages'
complete -c dodo -n __fish_use_subcommand -a help -d 'Show command syntax and Stata 19 manual URL'
complete -c dodo -n __fish_use_subcommand -a completions -d 'Generate shell completions'

# init
complete -c dodo -n '__fish_seen_subcommand_from init' -l project -d 'Initialize a project directory'
complete -c dodo -n '__fish_seen_subcommand_from init' -l name -x -d 'Project name'
complete -c dodo -n '__fish_seen_subcommand_from init' -l force -d 'Overwrite existing files'
complete -c dodo -n '__fish_seen_subcommand_from init' -l no-color -d 'Disable ANSI colors'

# run
complete -c dodo -n '__fish_seen_subcommand_from run' -s e -l execute -x -d 'Execute inline Stata code'
complete -c dodo -n '__fish_seen_subcommand_from run' -l config -r -d 'Path to dodo-config.toml'
complete -c dodo -n '__fish_seen_subcommand_from run' -l workdir -r -a '(__fish_complete_directories)' -d 'Working directory'
complete -c dodo -n '__fish_seen_subcommand_from run' -l ignore-cd -d 'Ignore cd commands'
complete -c dodo -n '__fish_seen_subcommand_from run' -l username -x -d 'Value returned by c(username)'
complete -c dodo -n '__fish_seen_subcommand_from run' -s q -l quiet -d 'Suppress command output'
complete -c dodo -n '__fish_seen_subcommand_from run' -l stata-version -x -a '19' -d 'Emulated Stata version'
complete -c dodo -n '__fish_seen_subcommand_from run' -l allow-gui-noop -d 'Treat GUI/plotting commands as no-ops'
complete -c dodo -n '__fish_seen_subcommand_from run' -l sandbox -d 'Restrict file access to --workdir'
complete -c dodo -n '__fish_seen_subcommand_from run' -l max-obs -x -d 'Maximum observations'
complete -c dodo -n '__fish_seen_subcommand_from run' -l max-loop-iters -x -d 'Maximum while-loop iterations'
complete -c dodo -n '__fish_seen_subcommand_from run' -l timeout-secs -x -d 'Timeout in seconds'
complete -c dodo -n '__fish_seen_subcommand_from run' -l timing -d 'Print elapsed execution time'
complete -c dodo -n '__fish_seen_subcommand_from run' -l log -d 'Tee plain-text transcript to <script>.log'
complete -c dodo -n '__fish_seen_subcommand_from run' -l log-file -r -d 'Tee plain-text transcript to file'
complete -c dodo -n '__fish_seen_subcommand_from run' -l log-append -d 'Append to tee log'
complete -c dodo -n '__fish_seen_subcommand_from run' -l no-log -d 'Disable tee logging'
complete -c dodo -n '__fish_seen_subcommand_from run' -l no-profile -d 'Skip profile.do startup loading'
complete -c dodo -n '__fish_seen_subcommand_from run' -l no-color -d 'Disable ANSI colors'

# repl
complete -c dodo -n '__fish_seen_subcommand_from repl' -l config -r -d 'Path to dodo-config.toml'
complete -c dodo -n '__fish_seen_subcommand_from repl' -l workdir -r -a '(__fish_complete_directories)' -d 'Working directory'
complete -c dodo -n '__fish_seen_subcommand_from repl' -l stata-version -x -a '19' -d 'Emulated Stata version'
complete -c dodo -n '__fish_seen_subcommand_from repl' -l allow-gui-noop -d 'Treat GUI/plotting commands as no-ops'
complete -c dodo -n '__fish_seen_subcommand_from repl' -l sandbox -d 'Restrict file access to --workdir'
complete -c dodo -n '__fish_seen_subcommand_from repl' -l framed -d 'Use framed line protocol'
complete -c dodo -n '__fish_seen_subcommand_from repl' -l no-banner -d 'Suppress startup banner'
complete -c dodo -n '__fish_seen_subcommand_from repl' -l no-color -d 'Disable ANSI colors'
complete -c dodo -n '__fish_seen_subcommand_from repl' -l no-profile -d 'Skip profile.do startup loading'
complete -c dodo -n '__fish_seen_subcommand_from repl' -l timing -d 'Show elapsed time per command'
complete -c dodo -n '__fish_seen_subcommand_from repl' -s e -l execute -x -d 'Run initial snippet'
complete -c dodo -n '__fish_seen_subcommand_from repl' -l history -r -d 'Custom history file path'

# pkg
complete -c dodo -n '__fish_seen_subcommand_from pkg; and not __fish_seen_subcommand_from list sync' -a 'list sync'
complete -c dodo -n '__fish_seen_subcommand_from pkg' -l config -r -d 'Path to dodo-config.toml'
complete -c dodo -n '__fish_seen_subcommand_from pkg' -l force -d 'Re-download cached packages'
complete -c dodo -n '__fish_seen_subcommand_from pkg' -l no-color -d 'Disable ANSI colors'

# completions
complete -c dodo -n '__fish_seen_subcommand_from completions' -a 'bash zsh fish'

# help
complete -c dodo -n '__fish_seen_subcommand_from help' -l open -d 'Open manual page in browser'
complete -c dodo -n '__fish_seen_subcommand_from help' -s l -l list -d 'List all built-in help topics'
complete -c dodo -n '__fish_seen_subcommand_from help' -s s -l search -x -d 'Search built-in help entries'
complete -c dodo -n '__fish_seen_subcommand_from help' -l no-color -d 'Disable ANSI colors'
"#,
    );

    for topic in all_topic_names() {
        out.push_str(&format!(
            "complete -c dodo -n '__fish_seen_subcommand_from help' -a '{topic}'\n"
        ));
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn generates_valid_non_empty_scripts_for_all_shells() {
        let bash = generate(Shell::Bash);
        assert!(bash.contains("_dodo_completions"));
        assert!(bash.contains("complete -F _dodo_completions dodo"));
        assert!(bash.contains("xtreg"));

        let zsh = generate(Shell::Zsh);
        assert!(zsh.contains("#compdef dodo"));
        assert!(zsh.contains("compdef _dodo dodo"));
        assert!(zsh.contains("regress"));

        let fish = generate(Shell::Fish);
        assert!(fish.contains("complete -c dodo"));
        assert!(fish.contains("xtreg"));
        assert!(fish.contains("completions"));
    }
}
