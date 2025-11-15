clc;
clear varriables;
close all;

%%

load doppler.dat;

dddp = doppler(:,5)/1575.42e6.*299792458;