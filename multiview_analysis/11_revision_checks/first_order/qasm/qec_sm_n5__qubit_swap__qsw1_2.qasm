OPENQASM 2.0;
include "qelib1.inc";
gate syndrome q0,q1,q2,q3,q4 { cx q0,q3; cx q1,q3; cx q1,q4; cx q2,q4; }
qreg q[3];
qreg a[2];
creg c[3];
creg syn[2];
x q[0];
barrier q[0],q[1],q[2];
syndrome q[0],q[1],q[2],a[0],a[1];
measure a[0] -> syn[0];
measure a[1] -> syn[1];
if (syn == 1) x q[0];
if (syn == 2) x q[2];
if (syn == 3) x q[1];
measure q[0] -> c[0];
measure q[1] -> c[1];
measure q[2] -> c[2];
swap q[1],q[2];