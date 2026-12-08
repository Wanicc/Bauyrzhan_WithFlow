close all; clear; clc;

load('data_999.mat')

subplot(2,1,1)
plot(tcont./tauf,Ucont)
xlim([1000 1010])

subplot(2,1,2)
plot(tcont./tauf,xcont)

xlim([1000 1010])