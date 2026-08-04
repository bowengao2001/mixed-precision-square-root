This set of code is for testing our proposed mixed precision algorithms for computing the matrix square root. [See paper]

The codes are organized into folders /INCLUDE, /LIB, /SRC, /TEST, and some other files in the root folder.
The mathematical libraries LAPACK and OpenBLAS are needed for the implementation; users may set their own paths in "make.inc".
A blank MATLAB file "output.m" is created in the root folder for data processing if needed.

In the TEST folder, there are several test files:
· "test_xxx_correctness" refer to the accuracy tests, and "test_xxx_efficiency" refer to the performance tests.
· "test_mpsqrtm_xxx", "test_mpsymsqrtm_xxx", "test_cmpsqrtm_xxx" refer to the tests for matrix square roots of real matrices, real symmetric matrices, and complex matrices.
· Users may run the following command "make clean; make" in the root folder to build the libraries, and then run "./test_xxx_xxx.exe" in the TEST folder. Parameters such as "M 3" need to be added for efficiency tests, which refer to the methods and the times of repeat.

Paper:
A mixed precision algorithm for the matrix square root. Bowen Gao, Daniel Kressner, and Meiyue Shao. (2026) arXiv:2607.12430

Copyright: All rights reserved
