import argparse, linecache, os, re, sys, textwrap, traceback

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

class ParagraphHelpFormatter(argparse.HelpFormatter):
    '''
    By default, argparse joins a program's description into a single paragraph. This keeps
    paragraphs (which are separated by a blank line) and list items like '1) ...' or 'Note 1: ...'
    apart, while still wrapping them to suit the width of the terminal.
    '''
    ITEM_REGEX = re.compile(r"\d+\) |Note \d+: ")
    
    def _fill_text(self, text, width, indent):
        # Divide text into paragraphs and list items
        blocks = [[]]
        for line in text.splitlines():
            line = line.strip()
            if line == "":
                blocks.extend([None, []]) # None indicates a blank line
            elif ParagraphHelpFormatter.ITEM_REGEX.match(line):
                blocks.append([line])
            else:
                blocks[-1].append(line)
        
        # Wrap each of these
        output = []
        for block in blocks:
            if block == None:
                output.append("")
            elif block != []:
                block = " ".join(block)
                item = ParagraphHelpFormatter.ITEM_REGEX.match(block)
                hangingIndent = " " * len(item.group()) if item and block[0].isdigit() else ""
                output.append(textwrap.fill(block, width, initial_indent=indent, subsequent_indent=indent + hangingIndent))
        return re.sub(r"\n{3,}", "\n\n", "\n".join(output)).strip("\n")

def is_expected_error(error):
    '''
    Determines if an error was raised intentionally by BINge to tell the user about a problem
    e.g., with their inputs, as opposed to it indicating a bug.
    
    Parameters:
        error -- an Exception that has been caught.
    Returns:
        isExpected -- a boolean which is True if the error's message should be all that
                      the user needs to see.
    '''
    # Errors which are specific to BINge are always intentional
    definedIn = getattr(sys.modules.get(type(error).__module__), "__file__", None)
    if definedIn != None and os.path.abspath(definedIn).startswith(BASE_DIR + os.sep):
        return True
    if not isinstance(error, (FileNotFoundError, FileExistsError, ValueError)):
        return False
    
    # Find the line of code which raised the error
    frame = traceback.extract_tb(error.__traceback__)[-1]
    line = linecache.getline(frame.filename, frame.lineno).strip()
    
    "Errors from other processes are raised again, so we can't be sure where they came from"
    isOurs = os.path.abspath(frame.filename).startswith(BASE_DIR + os.sep) \
        and os.path.basename(frame.filename) != "thread_workers.py"
    return isOurs and line.startswith("raise ") and error.__cause__ == None

def run_main(main):
    '''
    Runs a program such that expected errors are shown as a simple message, without the
    traceback that is otherwise needed to investigate unexpected ones.
    
    Parameters:
        main -- the program's main function.
    '''
    try:
        main()
    except Exception as error:
        if not is_expected_error(error):
            raise
        print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(1)
    except KeyboardInterrupt:
        print("Interrupted by user; run the same command again to resume.", file=sys.stderr)
        sys.exit(130)
