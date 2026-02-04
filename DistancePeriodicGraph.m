clc
close all
clear all
format long

Br=100e6;    %调制带宽
PRT=0.3e-3;     %调制周期
Fs=500e3;     %采样频率
minR=2;       %处理起始距离
maxR=15;      %处理终止距离
C=3e8;         %光速
PRF=1/PRT;     %重复频率
%读取数据
load('E:\桌面\LSS2.0数据\大疆悟2（02）\大疆悟2（02）\0\02-2023.11.12-0.3-100-8-K (1).mat')
%调取数据
Echo=echoes.channelA;     %原始I/Q回波数据
%距离维处理
Nr=size(Echo,1);
Na=size(Echo,2);
Echo_Postive=Echo(1:floor(Nr/2),:); %取正调频数据
Echo_RDC=Echo_Postive-ones(floor(Nr/2),1)*mean(Echo_Postive,1); %去直流
%%距离维匹配滤波
Nfft=2^(nextpow2(floor(Nr/2))+2);  %距离维傅里叶变换点数
EchoFFT=fftshift(fft(Echo_RDC.*(hamming(floor(Nr/2))*ones(1,Na)),Nfft),1);%距离维匹配处理
EchoFFT_Eff=EchoFFT(Nfft/2+1:Nfft,:);  %FFT正半轴有效数据

minP=round(Br/(PRT/2)*(2*minR/C)/(Fs/Nfft)); %数据起始点（对应最小距离处）
maxP=round(Br/(PRT/2)*(2*maxR/C)/(Fs/Nfft)); %数据结束点（对应最大距离处）
MaiyaCut=EchoFFT_Eff(minP:maxP,:);
%Nrp=maxP-minP+1;  %处理的距离波门数目
Nrp=maxP-minP+1;  %距离波门数目
Rr=linspace(minR,maxR,Nrp);
time=Na*PRT;
EchoFFT_Cut=EchoFFT_Eff(minP:maxP,:);
figure;imagesc(1:Na,Rr,abs(EchoFFT_Cut));axis xy;xlabel('周期数');ylabel('距离（m）');
figure;imagesc(0:time,Rr,abs(EchoFFT_Cut));axis xy;xlabel('时间（s）');ylabel('距离（m）');
% MTI
% h=[1 -1];%两脉冲MTI对消器系数
% Gc_out=conv2(MaiyaCut,h);
% GC_out=Gc_out(:,2:end-1);%去除暂态相应
% figure;imagesc(1:size(GC_out,2),Rr,db(GC_out),[-35 0]);colormap(jet);

%%生成微多普勒图像
r1 = EchoFFT_Cut(28,100:600);
lengthSignal=length(r1);
nFFT=2^nextpow2(lengthSignal);
T=1:lengthSignal;
Tt = linspace(0,0.15,500);
WinSize=12;
Win=gausswin(WinSize+1-mod(WinSize,2));
timeFrequecy = fftshift(tfrstft(r1' ,T,nFFT, Win),1);
figure,imagesc([0,Tt],[-1500 1500],db(abs(timeFrequecy)/max (max(abs(timeFrequecy)))), [-30 0]);
colormap (jet);xlabel('时间（s）');ylabel( '频率(Hz)');
set(gca,'YDir','reverse');




