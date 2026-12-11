# IRMA Config to allow use $NF_WORK as its tmp space instead of /tmp
# This may be useful if /tmp is unevenly allocated. It may even be a
# more useful default in many cases.
ALLOW_TMP=1
TMP="$PWD"
