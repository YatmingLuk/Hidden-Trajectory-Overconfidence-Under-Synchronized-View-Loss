"""Extract only author-named sensors from the fetched final solid block."""
import py7zr
for n in (14,16):
    targets=['GPSData.txt','IMUData_raw_sensor_44_bytes.txt','readme-imu.txt',
             'IMUDatafilter.txt' if n==14 else 'IMUData.txt']
    with py7zr.SevenZipFile(f'd{n}.sparse') as z:
        z.extract(path=f'd{n}_selected',targets=[f'{n}/Others/{p}' for p in targets])
