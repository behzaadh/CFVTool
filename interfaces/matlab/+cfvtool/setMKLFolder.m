function setMKLFolder(folder)
%SETMKLFOLDER Folder of the library mkl_rt of Intel oneMKL, if it is in an unusual place.
%   Call it before the first solver. oneMKL is found without it in the standard folder of its installer.

cfvtool_mex('setMKLFolder', folder);
end
