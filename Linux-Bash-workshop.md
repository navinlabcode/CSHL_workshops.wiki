# Linux/Bash for Bioinformatics

## The Goal

Eventually you will run into project that infeesible or even impossible to do on your personal computer. When that happens you will have to use a server and will likely interact with that server using a bash terminal. However Bash is usefull in bioinformatics beyond that for automation and easy text file manipulation.

This workshop will be focused on a few examples to demonstrate why bash scripting is valuable tool for bioinformaticians. In depth tutorials can be found elsewhere, for example: https://www.geeksforgeeks.org/introduction-linux-shell-shell-scripting/

##The basics

Commands are execturd by entering the command, the options, and the arguments in that order seperated by spaces. For example `head manifest.txt` prints the first 10 lines of manifest. If we wanted the first 20 lines instead we could use the -n option to specify a line count, it would look like `head -n20 manifest.txt`
Command can be followed by redirection symbols like > and | (this is the symbol from shift-backslash, not the letter l) to redirect the output of the command to a file in the case of > and into another command in the case of |.

Variables can be stored using the equal sign and called by precededing the variable name with a dollar sign so if we wanted to store a string and write it to a file we would do:
```bash
color="blue"
echo $color > color.txt
```
##The wonderful world of pipes and xargs
The ability to easily chain multiple commands together is one of the strongest features of Bash.

Piping means separating two commands with a “|” character which sends the output of the left command as input to the right command. What a command does with piped input is fairly command specific, but should be specified in the man page. The thing to look for is how it handles “standard input”. For example grep syntax is `grep pattern filepath` so you might expect it use the pipe input as the pattern, but what it actually does is use the input as a replacement for the contents of file.

But maybe you are piping a filepath into grep and you want grep to treat the input as a filepath. This is where xargs comes in. xargs lets you paste in the piped input as an “argument” into the command (to the end by default). Caution is advised with any command that modifies or delete files, in that case it a good practice to test using the -p flag, which will prompt you with the command to be executed and let you decide to run it or not.

In summary:
```bash
cat test.csv | grep foo # matches foo against “test.csv”
cat test.csv | xargs grep foo # runs `grep foo test.csv` matching foo against the content of test.csv
cat foo | xargs –I {} grep {} test.csv  # runs `grep foo test.csv` matching foo against the content of test.csv
```

