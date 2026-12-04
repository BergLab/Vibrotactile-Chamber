function D = read_accelerometer(filename)
%READ_ACCELEROMETER Read CRC-validated ADXL357 packets in raw counts.
% Each packet carries a timestamp (us), sequence number, 20-bit XYZ, and TTL flag.
% Returns time in seconds, acceleration in counts, and sampling rate.
    fid = fopen(filename,'rb');
    assert(fid>=0,'Cannot open %s',filename);
    raw = fread(fid,Inf,'*uint8');
    fclose(fid);
    assert(mod(numel(raw),23)==0,'Input is not aligned to 23-byte packets.');
    frames = reshape(raw,23,[]).';
    assert(all(frames(:,1)==165 & frames(:,2)==90 & frames(:,23)==85),'Unexpected packet header or tail.');
    crcTable = zeros(256,1,'uint16');
    for k = 0:255
        c = uint16(k);
        for b = 1:8
            if bitand(c,1), c = bitxor(bitshift(c,-1),uint16(hex2dec('A001')));
            else, c = bitshift(c,-1); end
        end
        crcTable(k+1) = c;
    end
    crc = repmat(uint16(65535),size(frames,1),1);
    for col = 3:20
        ix = double(bitxor(bitand(crc,uint16(255)),uint16(frames(:,col))))+1;
        crc = bitxor(bitshift(crc,-8),crcTable(ix));
    end
    stored = bitor(bitshift(uint16(frames(:,21)),8),uint16(frames(:,22)));
    frames = frames(crc==stored,:);
    u = double(frames(:,7))*2^24+double(frames(:,8))*2^16+double(frames(:,9))*256+double(frames(:,10));
    u = u+cumsum([0;diff(u)<-2^31])*2^32;
    D.t = (u-u(1))/1e6;
    D.Fs = 1/median(diff(D.t));
    D.x = decode20(frames,11);
    D.y = decode20(frames,14);
    D.z = decode20(frames,17);
    D.ttl = bitand(frames(:,20),1)~=0;
end

function v = decode20(frames,col)
    v = floor((double(frames(:,col))*65536+double(frames(:,col+1))*256+double(frames(:,col+2)))/16);
    v(v>=2^19) = v(v>=2^19)-2^20;
end
