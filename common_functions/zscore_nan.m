function z = zscore_nan(x)
    z = (x - mean(x,'omitnan')) ./ std(x,'omitnan');
end

