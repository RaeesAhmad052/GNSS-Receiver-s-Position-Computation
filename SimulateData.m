clc; clear all; close all; %#ok<*CLALL>

ephem = load('gpsephemNovaTel.dat');
load prange.dat;

fid1 = fopen('ephemeris_data_row.dat','w');
fid2 = fopen('pseudo_ranges.dat','w');

[m,n] = size(ephem);
 toe     = ephem(:,9);   
 A_1by2  = sqrt(ephem(:,10));
 e       = ephem(:,13);
 Omega0  = ephem(:,23);
 Omegadot= ephem(:,24);
 i0      = ephem(:,21);
 IDOT    = ephem(:,22);
 omega   = ephem(:,14);
 M0      = ephem(:,12);
 Delta_n = ephem(:,11);
 C_rc    = ephem(:,17);
 C_rs    = ephem(:,18);
 C_ic    = ephem(:,19);
 C_is    = ephem(:,20);
 C_uc    = ephem(:,15);
 C_us    = ephem(:,16);
id       = ephem(:,2);
%    1      2     3     4       5       6   7       8    9    10     11    12     13    14    15   16  
A = [toe, A_1by2, e, Omega0, Omegadot, i0, IDOT, omega, M0, Delta_n, C_rc, C_rs, C_ic, C_is, C_uc, C_us, id];
fprintf(fid1,"%35.25e\t\t%35.25e\t\t%35.25e\t\t%35.25e\t\t%35.25e\t\t%35.25e\t\t%35.25e\t\t%35.25e\t\t%35.25e\t\t%35.25e\t\t%35.25e\t\t%35.25e\t\t%35.25e\t\t%35.25e\t\t%35.25e\t\t%35.25e\t\t%d\n",A');
% fprintf(fid1,"%35.25e\t\t%35.25e\t\t%35.25e\t\t%35.25e\t\t%35.25e\t\t%35.25e\t\t%35.25e\t\t%35.25e\t\t%35.25e\t\t%35.25e\t\t%35.25e\n",A);

% id = [ 7,13,15,17,19,28,30];
for i = 1:length(id)
   
    idx = find(id(i,1) == prange(:,2));
    if(idx )
        fprintf(fid2,"%35.25e\t%35.25e\t%15d\t\n",prange(idx(1),1),prange(idx(1),3),prange(idx(1),2));
    end
end

fclose(fid1);
% fclose(fid2);