import os, platform, subprocess

class ExternalProgramError(Exception):
    pass

def run_program(cmd, description, stdin=None, stdout=None, windowsShell=False):
    '''
    Runs an external program and raises an error if it did not succeed. Success is determined
    by the program's exit code; the messages that programs write to stderr are not reliable for
    this purpose since they change between versions, depend on logging settings, and can be
    written before the program has actually finished its work.
    
    Parameters:
        cmd -- a list of strings (or values that can be converted to strings) giving the
               program and its arguments.
        description -- a string describing the operation for use in error messages.
        stdin -- (OPTIONAL) an open file (or pipe) to provide to the program as its stdin.
        stdout -- (OPTIONAL) a string indicating the location of a file to write the
                  program's stdout to. If not specified, stdout is only used in error messages.
        windowsShell -- (OPTIONAL) a boolean indicating whether the command needs to be run
                        through the shell when using Windows.
    '''
    cmd = [ str(x) for x in cmd ]
    useShell = windowsShell and platform.system() == "Windows"
    
    if stdout != None:
        with open(stdout, "wb") as fileOut:
            result = subprocess.run(cmd, stdin=stdin, stdout=fileOut, stderr=subprocess.PIPE, shell=useShell)
    else:
        result = subprocess.run(cmd, stdin=stdin, stdout=subprocess.PIPE, stderr=subprocess.PIPE, shell=useShell)
    
    if result.returncode != 0:
        # Some programs (e.g., MMseqs2) write the useful part of their error messages to stdout
        messages = [ x.decode("utf-8", errors="replace").strip() for x in [result.stdout, result.stderr] if x ]
        raise ExternalProgramError(f"{description} failed with exit code {result.returncode}\n" +
                                   f"Command: {' '.join(cmd)}\n" + "\n".join(messages))
