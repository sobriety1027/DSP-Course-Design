function [x, starts, nk, ng] = gen_dtmf(seq, fs, keyDur, gap, randPhase)
%GEN_DTMF 生成 DTMF 双音多频拨号序列
%   [x, starts, nk, ng] = GEN_DTMF(seq, fs, keyDur, gap, randPhase)
%
%   输入
%     seq      : 拨号字符串, 例如 '1590791#*4' (支持 0-9 * # A-D)
%     fs       : 采样率 Hz
%     keyDur   : 每键持续时间 s
%     gap      : 键间静音时长 s
%     randPhase: 1=每个音加随机初相(更接近真实), 0=固定零初相(便于理论核对)
%
%   输出
%     x      : 合成后的离散序列 (行向量)
%     starts : 每个键音段起始样本的下标 (0 基, 与 C/Python 习惯一致, 取段用 x(st+1:st+nk))
%     nk, ng : 键音长度 / 静音长度 (点)
%
%   信号模型 (ITU-T Q.23):
%     s(n) = sin(2*pi*fL*n/fs + phiL) + sin(2*pi*fH*n/fs + phiH)
%   其中 fL 取自低频组 {697,770,852,941} Hz, fH 取自高频组 {1209,1336,1477,1633} Hz

ROW = [697 770 852 941];                    % 低频组 fL (row)
COL = [1209 1336 1477 1633];                % 高频组 fH (column)
KEYMAP = {'1','2','3','A'; '4','5','6','B'; '7','8','9','C'; '*','0','#','D'};

nk = round(keyDur * fs);                    % 键样点数
ng = round(gap * fs);                       % 静音样点数
if nargin < 5, randPhase = 1; end
if nargin < 2, fs = 8000; end

x = zeros(1, (nk + ng) * numel(seq));       % 预分配, 末段静音多余部分后面裁掉
starts = zeros(1, numel(seq));
pos = 0;                                    % 0 基游标
for i = 1:numel(seq)
    [tf, loc] = ismember(seq(i), KEYMAP);   % 查表定位行(低频)列(高频)
    if ~tf
        error('gen_dtmf:badKey', '非法按键字符: %s', seq(i));
    end
    [r, c] = ind2sub(size(KEYMAP), loc);
    fL = ROW(r); fH = COL(c);
    n = 0:nk-1;
    if randPhase
        phiL = 2*pi*rand; phiH = 2*pi*rand; % 随机初相
    else
        phiL = 0; phiH = 0;
    end
    starts(i) = pos;
    x(pos+1 : pos+nk) = sin(2*pi*fL*n/fs + phiL) + sin(2*pi*fH*n/fs + phiH);
    pos = pos + nk + ng;                    % 中间留 ng 点静音
end
x = x(1 : pos - ng);                        % 裁掉最后一个键后的静音
