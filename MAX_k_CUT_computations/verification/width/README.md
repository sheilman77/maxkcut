# Additional check of the three Part II width tables

The inherited code is in width_cert.py and check_width.py. The files in certified/ and refined/ are its reference rows. This folder is separate from the four-cell proofs.

Run the following from this directory with Python and python-flint. Keep assertions enabled.

    python3 width_cert.py computed
    python3 check_width.py computed
    python3 higher.py higher
    python3 finely.py
    python3 comparison.py

The first two commands are the ordinary 128-bit replay. The third increases precision to 192 bits without changing the mesh. The fourth doubles the number of t panels at 192 bits. The last command uses rationals to compare all 615 recorded bounds with the refined bounds.

The log audit-higher.log also records an extra comparison with the coarser 192-bit run. Three B coefficients in that test were one rounding unit lower. The refined run improves every coefficient, as recorded in comparison.log.
