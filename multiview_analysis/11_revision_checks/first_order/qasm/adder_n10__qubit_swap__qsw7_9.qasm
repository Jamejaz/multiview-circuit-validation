OPENQASM 2.0;
include "qelib1.inc";
gate majority q0,q1,q2 { cx q2,q1; cx q2,q0; ccx q0,q1,q2; }
gate unmaj q0,q1,q2 { ccx q0,q1,q2; cx q2,q0; cx q0,q1; }
qreg cin[1];
qreg a[4];
qreg b[4];
qreg cout[1];
creg ans[5];
x a[0];
x b[0];
x b[1];
x b[2];
x b[3];
majority cin[0],b[0],a[0];
majority a[0],b[1],a[1];
majority a[1],b[2],a[2];
majority a[2],b[3],a[3];
cx a[3],cout[0];
unmaj a[2],b[3],a[3];
unmaj a[1],b[2],a[2];
unmaj a[0],b[1],a[1];
unmaj cin[0],b[0],a[0];
measure b[0] -> ans[0];
measure b[1] -> ans[1];
measure b[2] -> ans[2];
measure b[3] -> ans[3];
measure cout[0] -> ans[4];
swap b[2],cout[0];