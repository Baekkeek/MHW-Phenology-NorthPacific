function B = block_avg(A, block)
%BLOCK_AVG  NaN-aware block average for 2D or 3D arrays.
%   B = BLOCK_AVG(A, block) averages over non-overlapping (block x block)
%   spatial windows in the first two dimensions. NaN values are skipped.
%
%   Input:
%     A      : (m x n) 2D array, OR (m x n x t) 3D array
%     block  : integer aggregation factor (e.g. 2 for 2x2 averaging)
%
%   Output:
%     B      : aggregated array of size (floor(m/block) x floor(n/block) [x t])
%
%   If m or n is not divisible by block, the trailing rows/columns are dropped.

    if block == 1, B = A; return; end

    sz = size(A);
    m  = sz(1);  n = sz(2);
    mb = floor(m/block) * block;
    nb = floor(n/block) * block;

    if ndims(A) == 2
        Ac = A(1:mb, 1:nb);
        Ar = reshape(Ac, block, mb/block, block, nb/block);
        B  = squeeze(mean(mean(Ar, 1, 'omitnan'), 3, 'omitnan'));
    elseif ndims(A) == 3
        t  = sz(3);
        Ac = A(1:mb, 1:nb, :);
        Ar = reshape(Ac, block, mb/block, block, nb/block, t);
        B  = squeeze(mean(mean(Ar, 1, 'omitnan'), 3, 'omitnan'));
    else
        error('block_avg: A must be 2D or 3D.');
    end
end
