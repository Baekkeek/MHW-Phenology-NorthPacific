function [pairs, peakDay, peakValue, duration] = fith_peak(y_full, th)
% findThresholdPeaks  한 주기(1…T) 데이터에서
%                     “incr→decr” 구간별 피크값, 피크일, 지속일을 계산
%
%   INPUTS:
%     y_full [T×1]   : 피팅된 1…T일 값
%     th     [1×1]   : threshold (수평 y-line)
%
%   OUTPUTS:
%     pairs      [N×2] : 각 peak 구간의 교차점 인덱스 [incr_idx, decr_idx]
%     peakDay    [N×1] : 각 peak 구간 내 최대값이 나오는 일자
%     peakValue  [N×1] : 각 peak 구간의 최대값
%     duration   [N×1] : 각 peak 구간의 총 일수

T = numel(y_full);
y = y_full(:);
% 1) threshold 차이의 부호 변화 (wrap-around 포함)
s   = y - th;
idx = find( s(1:end-1).*s(2:end) < 0 );
if s(end)*s(1) < 0
    idx(end+1) = T;
end

% 2) 각 교차점에서 incr/decr 구분
dir = repmat("decr",numel(idx),1);
up  = s(idx) < 0;      % s<0 → 다음엔 오름차순 구간 진입
dir(up) = "incr";

% 3) incr→decr 페어만 골라내기
pairs = zeros(0,2);
nC    = numel(idx);
for k = 1:nC
    k2 = mod(k,nC) + 1;
    if dir(k)=="incr" && dir(k2)=="decr"
        pairs(end+1,:) = [idx(k), idx(k2)];
    end
end

% 4) 페어별 피크 정보 계산
nP          = size(pairs,1);
peakDay     = nan(nP,1);
peakValue   = nan(nP,1);
duration    = nan(nP,1);

for p = 1:nP
    i1 = pairs(p,1);
    i2 = pairs(p,2);
    if i2 > i1
        seg = (i1:i2).';
    else
        seg = [(i1:T).'; (1:i2).'];
    end
    yy = y(seg);
    [pv, im]    = max(yy);
    peakValue(p)= pv;
    peakDay(p)  = seg(im);
    duration(p) = numel(seg);
end
end
