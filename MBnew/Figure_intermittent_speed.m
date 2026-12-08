close all; clear; clc;

load('data_intermittent.mat')

figure('Position',[10 10 300 200])
[N,edges] = histcounts(Ucont,200);
loglog(edges(1:end-1),N,'.')
xlabel('$|U|$','Interpreter','latex')
ylabel('N','Interpreter','latex')