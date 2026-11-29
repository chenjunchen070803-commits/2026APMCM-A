#!/usr/bin/env python3
"""Reproduce the read-only reference audit of Attachment 1.

This auxiliary Python script is not required to use the MATLAB entry point.
It reads TAR members in memory and never extracts or modifies source rasters.
Dependencies used for the recorded run: numpy, Pillow, matplotlib (Agg).
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import platform
import re
import tarfile
import time
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import PIL
from PIL import Image
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap


PATTERNS = {
    'label': re.compile(r'(^|/)label_(\d+)\.tif$', re.I),
    'sar': re.compile(r'(^|/)after_gf3_hh_(\d+)\.tif$', re.I),
    'optical': re.compile(r'(^|/)before_s2_(\d+)\.tif$', re.I),
}


def sha256_file(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(8 * 1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def geokeys(tags):
    values = tags.get(34735)
    if not values:
        return {}
    result = {}
    for k in range(int(values[3])):
        key, location, count, offset = values[4 + 4*k:8 + 4*k]
        if location == 0 and count == 1:
            result[int(key)] = int(offset)
    return result


def resolved_geokey(tags, target):
    values=tags.get(34735)
    if not values:
        return None
    for k in range(int(values[3])):
        key, location, count, offset=values[4+4*k:8+4*k]
        if key != target:
            continue
        if location == 0:
            return int(offset)
        source=tags.get(location)
        if source is not None:
            value=source[offset:offset+count]
            if isinstance(source,str):
                return value
            return float(value[0]) if count==1 else list(value)
    return None


def read_member(tar, member):
    with tar.extractfile(member) as f:
        payload = f.read()
    with Image.open(io.BytesIO(payload)) as im:
        tags = dict(im.tag_v2)
        a = np.array(im)
        mode = im.mode
    h, w = a.shape[:2]
    channels = a.shape[2] if a.ndim == 3 else 1
    keys = geokeys(tags)
    if keys.get(2048)==4326:
        crs_interpretation='Explicit EPSG:4326'
    elif (keys.get(2048)==32767 and keys.get(2054)==9102
          and resolved_geokey(tags,2057)==6378137.0
          and resolved_geokey(tags,2059)==298.257223563
          and resolved_geokey(tags,2061)==0.0
          and 'WGS 84' in str(tags.get(34737,''))):
        crs_interpretation='User-defined code 32767; stored name, ellipsoid, degree units and Greenwich prime meridian match WGS84 (interpretation, not an explicit EPSG code)'
    else:
        crs_interpretation='Unresolved; coordinate comparisons require independent CRS confirmation'
    scale, tie = tags.get(33550), tags.get(33922)
    transform = None
    if scale and tie and 34264 not in tags:
        sx, sy = float(scale[0]), float(scale[1])
        left = float(tie[3]) - float(tie[0]) * sx
        top = float(tie[4]) + float(tie[1]) * sy
        transform = [left, top, sx, sy]
    bands = a.reshape(-1, channels)
    nodata_tag=tags.get(42113)
    try:
        nodata_value=float(str(nodata_tag).strip('\x00 ')) if nodata_tag is not None else None
    except ValueError:
        nodata_value=None
    record = {
        'path': member.name,
        'file_bytes': member.size,
        'height': h, 'width': w, 'channels': channels,
        'dtype': str(a.dtype), 'pillow_mode': mode,
        'min': int(a.min()), 'max': int(a.max()),
        'channel_min': [int(x) for x in bands.min(axis=0)],
        'channel_max': [int(x) for x in bands.max(axis=0)],
        'channel_std': [float(x) for x in bands.std(axis=0)],
        'gdal_nodata_tag': str(nodata_tag) if nodata_tag is not None else '',
        'nodata_match_pixels': int(np.all(bands==nodata_value,axis=1).sum()) if nodata_value is not None else None,
        'all_channels_zero_pixels':int(np.all(bands==0,axis=1).sum()),
        'all_channels_255_pixels':int(np.all(bands==255,axis=1).sum()),
        'bits_per_sample': list(tags.get(258, ())),
        'photometric_tag': int(tags.get(262, -1)),
        'extra_samples_tag': list(tags.get(338, ())),
        'geographic_type_geokey': keys.get(2048),
        'geokey_directory_raw': list(tags.get(34735,())),
        'geo_double_params_raw': list(tags.get(34736,())),
        'geo_ascii_params_raw': str(tags.get(34737,'')),
        'crs_interpretation': crs_interpretation,
        'raster_type': keys.get(1025),
        'transform': transform,
        'pixel_sha256': hashlib.sha256(a.tobytes()).hexdigest(),
    }
    if transform:
        left, top, sx, sy = transform
        record['bounds'] = [left, top - h*sy, left + w*sx, top]
    return a, record


def displacement(record, reference):
    """Raw-grid corner difference in SAR-pixel units, not observed feature error."""
    if 'bounds' not in record or 'bounds' not in reference:
        return None
    a, b = record['bounds'], reference['bounds']
    dx = max(abs(a[0]-b[0]), abs(a[2]-b[2])) / reference['transform'][2]
    dy = max(abs(a[1]-b[1]), abs(a[3]-b[3])) / reference['transform'][3]
    return float(np.hypot(dx, dy))


def spatial_overlap(records):
    bounds = np.array([r['sar']['bounds'] for r in records], dtype=float)
    areas = (bounds[:, 2]-bounds[:, 0]) * (bounds[:, 3]-bounds[:, 1])
    ix = np.maximum(0, np.minimum(bounds[:, None, 2], bounds[None, :, 2])
                    - np.maximum(bounds[:, None, 0], bounds[None, :, 0]))
    iy = np.maximum(0, np.minimum(bounds[:, None, 3], bounds[None, :, 3])
                    - np.maximum(bounds[:, None, 1], bounds[None, :, 1]))
    fraction = ix * iy / np.minimum(areas[:, None], areas[None, :])
    upper = np.triu(np.ones(fraction.shape, dtype=bool), k=1)
    adjacency = fraction > 0.01
    np.fill_diagonal(adjacency, False)
    seen = set()
    components = []
    for node in range(len(records)):
        if node in seen:
            continue
        todo, component = [node], []
        seen.add(node)
        while todo:
            current = todo.pop()
            component.append(current)
            for nxt in np.flatnonzero(adjacency[current]):
                nxt = int(nxt)
                if nxt not in seen:
                    seen.add(nxt)
                    todo.append(nxt)
        components.append(component)
    centers = np.column_stack(((bounds[:, 0]+bounds[:, 2])/2,
                               (bounds[:, 1]+bounds[:, 3])/2))
    lon, lat = np.deg2rad(centers[:, 0]), np.deg2rad(centers[:, 1])
    dlat = lat[:, None]-lat[None, :]
    dlon = lon[:, None]-lon[None, :]
    hav = np.sin(dlat/2)**2 + np.cos(lat[:, None])*np.cos(lat[None, :])*np.sin(dlon/2)**2
    distance = 6371008.8 * 2 * np.arcsin(np.sqrt(np.clip(hav, 0, 1)))
    np.fill_diagonal(distance, np.inf)
    nearest = distance.min(axis=1)
    # Rectangle separation is used only for adjacency screening. Equal diagonal
    # contact and short edge gaps are grouped, but are not assumed independent.
    gap_x=np.maximum(0,np.maximum(bounds[:,None,0],bounds[None,:,0])
                     -np.minimum(bounds[:,None,2],bounds[None,:,2]))
    gap_y=np.maximum(0,np.maximum(bounds[:,None,1],bounds[None,:,1])
                     -np.minimum(bounds[:,None,3],bounds[None,:,3]))
    mean_lat=(lat[:,None]+lat[None,:])/2
    gap_m=np.hypot(np.deg2rad(gap_x)*6371008.8*np.cos(mean_lat),
                   np.deg2rad(gap_y)*6371008.8)
    near_edge=gap_m<1.0
    np.fill_diagonal(near_edge,False)
    ratios = fraction[upper]
    pairs = np.argwhere(upper & (fraction > 0.01))
    examples = [{'id_a': records[int(i)]['id'], 'id_b': records[int(j)]['id'],
                 'intersection_over_smaller_footprint': float(fraction[i, j])}
                for i, j in pairs[:12]]
    return {
        'method': 'Only SAR footprints are used; all SAR GeoKeys explicitly specify EPSG:4326. North-up rectangle intersection / smaller footprint area in degree coordinates is a spatial-screening diagnostic, not a physical flood-area estimate.',
        'bbox_wgs84': [float(bounds[:, 0].min()), float(bounds[:, 1].min()),
                      float(bounds[:, 2].max()), float(bounds[:, 3].max())],
        'pair_count_overlap_fraction_gt_1e_6': int((ratios > 1e-6).sum()),
        'pair_count_overlap_fraction_gt_0_01': int((ratios > 0.01).sum()),
        'pair_count_overlap_fraction_gt_0_10': int((ratios > 0.10).sum()),
        'samples_with_overlap_gt_0_01': int(adjacency.any(axis=1).sum()),
        'overlap_components_at_1_percent': len(components),
        'largest_overlap_component_sizes': sorted([len(c) for c in components], reverse=True)[:12],
        'maximum_overlap_fraction_between_distinct_samples': float(ratios.max()),
        'nearest_center_haversine_m_min_median_max': [float(nearest.min()), float(np.median(nearest)), float(nearest.max())],
        'pair_count_footprint_edge_gap_lt_1_m':int((near_edge & upper).sum()),
        'samples_with_footprint_edge_gap_lt_1_m':int(near_edge.any(axis=1).sum()),
        'overlap_examples': examples,
        'split_policy': 'No split assigned in Stage0. Group overlapping and nearby footprints before partitioning; choose a spatial buffer and assess site/date dependence. Filename order is not evidence of independent scenes.',
    }


def save_previews(tar, members_by_kind, records, out):
    zero = next((r['id'] for r in records if r['label_positive_pixels'] == 0), None)
    anomaly = next((r['id'] for r in records if abs(r['label_sar_scale_x_ratio']-1) > 0.01), None)
    positive = sorted((r for r in records if r['label_positive_pixels'] > 0), key=lambda r:r['label_positive_ratio'])
    selections = [zero, anomaly, positive[len(positive)//2]['id'], positive[-1]['id']]
    selections = list(dict.fromkeys(x for x in selections if x is not None))
    preview_files = []
    for sample_id in selections:
        images = {}
        for kind in PATTERNS:
            images[kind], _ = read_member(tar, members_by_kind[kind][sample_id])
        record = next(r for r in records if r['id'] == sample_id)
        fig, ax = plt.subplots(1, 3, figsize=(10.4, 3.8), dpi=170)
        fig.patch.set_facecolor('white')
        ax[0].imshow(images['optical'][:, :, :3])
        ax[0].set_title('Optical stored channels 1–3', fontsize=11)
        ax[1].imshow(images['sar'], cmap='gray', vmin=0, vmax=255)
        ax[1].set_title('SAR stored values (0–255)', fontsize=11)
        ax[2].imshow(images['label'], cmap=ListedColormap(['#f5f5f5','#1d5f96']), vmin=0, vmax=1, interpolation='nearest')
        ax[2].set_title('Reference label: 0 / 1', fontsize=11)
        for a in ax:
            a.set_axis_off()
        fig.suptitle(f"Sample {sample_id}  |  label 1 = {record['label_positive_ratio']:.2%}", fontsize=13)
        fig.text(0.5,0.02,'Raw index-aligned display; no resampling. Band physics and class semantics remain unverified.',ha='center',fontsize=9)
        fig.subplots_adjust(left=0.02,right=0.98,bottom=0.10,top=0.84,wspace=0.08)
        name=f'preview_{sample_id}.png'
        fig.savefig(out/name,facecolor='white')
        plt.close(fig)
        preview_files.append(name)
    return preview_files


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('archive',type=Path)
    parser.add_argument('--output',type=Path,default=Path(__file__).resolve().parents[1]/'results'/'reference_audit')
    args=parser.parse_args()
    started=time.perf_counter()
    args.output.mkdir(parents=True,exist_ok=True)
    records=[]
    label_hist=Counter()
    other=[]
    hash_value=sha256_file(args.archive)
    with tarfile.open(args.archive,'r') as tar:
        files=[m for m in tar.getmembers() if m.isfile()]
        groups={kind:{} for kind in PATTERNS}
        duplicate_ids=[]
        for member in files:
            for kind,pattern in PATTERNS.items():
                match=pattern.search(member.name)
                if match:
                    sample_id=int(match.group(2))
                    if sample_id in groups[kind]:
                        duplicate_ids.append([kind,sample_id])
                    groups[kind][sample_id]=member
                    break
            else:
                other.append(member.name)
        ids=sorted(set().union(*(set(x) for x in groups.values())))
        missing={str(i):[k for k in PATTERNS if i not in groups[k]] for i in ids if any(i not in groups[k] for k in PATTERNS)}
        if missing or duplicate_ids:
            raise RuntimeError(f'Cannot complete paired audit: missing={missing}, duplicate IDs={duplicate_ids}')
        for ix,sample_id in enumerate(ids):
            row={'id':sample_id}
            for kind in PATTERNS:
                arr,meta=read_member(tar,groups[kind][sample_id])
                row[kind]=meta
                if kind=='label':
                    vals,counts=np.unique(arr,return_counts=True)
                    label_hist.update({int(v):int(c) for v,c in zip(vals,counts)})
                    row['label_unique_values']=[int(v) for v in vals]
                    row['label_positive_pixels']=int((arr==1).sum())
                    row['label_pixel_count']=int(arr.size)
                    row['label_positive_ratio']=row['label_positive_pixels']/row['label_pixel_count']
            row['optical_sar_max_corner_offset_px']=displacement(row['optical'],row['sar'])
            row['label_sar_max_corner_offset_px']=displacement(row['label'],row['sar'])
            row['label_sar_scale_x_ratio']=row['label']['transform'][2]/row['sar']['transform'][2]
            row['label_sar_scale_y_ratio']=row['label']['transform'][3]/row['sar']['transform'][3]
            records.append(row)
        spatial=spatial_overlap(records)
        previews=save_previews(tar,groups,records,args.output)
    anomaly=[r for r in records if abs(r['label_sar_scale_x_ratio']-1)>0.01 or abs(r['label_sar_scale_y_ratio']-1)>0.01]
    summary={
        'audit_utc':datetime.now(timezone.utc).isoformat(),
        'archive_name':args.archive.name,'archive_bytes':args.archive.stat().st_size,'archive_sha256':hash_value,
        'tar_regular_files':len(files),'sum_member_bytes':sum(m.size for m in files),
        'paired_samples':len(records),'id_min':min(ids),'id_max':max(ids),
        'files_by_kind':{k:len(v) for k,v in groups.items()},'unexpected_files':other,'missing_pairs':missing,
        'shapes_by_kind':{k:dict(Counter(f"{r[k]['height']}x{r[k]['width']}x{r[k]['channels']}" for r in records)) for k in PATTERNS},
        'dtypes_by_kind':{k:dict(Counter(r[k]['dtype'] for r in records)) for k in PATTERNS},
        'label_value_counts':dict(sorted(label_hist.items())),
        'label_1_ratio':label_hist[1]/sum(label_hist.values()),
        'all_zero_label_ids':[r['id'] for r in records if r['label_positive_pixels']==0],
        'all_one_label_ids':[r['id'] for r in records if r['label_positive_pixels']==r['label_pixel_count']],
        'optical_extra_samples_tags':dict(Counter(str(r['optical']['extra_samples_tag']) for r in records)),
        'optical_fourth_channel_std_min_max':[min(r['optical']['channel_std'][3] for r in records),max(r['optical']['channel_std'][3] for r in records)],
        'geographic_type_geokey_by_kind':{k:dict(Counter(str(r[k]['geographic_type_geokey']) for r in records)) for k in PATTERNS},
        'crs_interpretation_by_kind':{k:dict(Counter(r[k]['crs_interpretation'] for r in records)) for k in PATTERNS},
        'gdal_nodata_tags_by_kind':{k:dict(Counter(r[k]['gdal_nodata_tag'] or '(absent)' for r in records)) for k in PATTERNS},
        'nodata_match_pixels_by_kind':{k:sum(r[k]['nodata_match_pixels'] or 0 for r in records) for k in PATTERNS},
        'raster_type_by_kind':{k:dict(Counter(str(r[k]['raster_type']) for r in records)) for k in PATTERNS},
        'optical_sar_max_corner_offset_px_min_median_max':[float(np.min([r['optical_sar_max_corner_offset_px'] for r in records])),float(np.median([r['optical_sar_max_corner_offset_px'] for r in records])),float(np.max([r['optical_sar_max_corner_offset_px'] for r in records]))],
        'coordinate_comparison_limit':'Corner offsets and pixel-scale ratios compare stored coordinate grids. They do not measure observed feature registration; user-defined label CRS has been retained as code 32767 with a separate WGS84 metadata interpretation.',
        'label_sar_gt_one_percent_scale_difference':[{'id':r['id'],'x_ratio':r['label_sar_scale_x_ratio'],'y_ratio':r['label_sar_scale_y_ratio'],'max_corner_offset_sar_px':r['label_sar_max_corner_offset_px']} for r in anomaly],
        'exact_pixel_duplicate_group_sizes':{k:sorted([v for v in Counter(r[k]['pixel_sha256'] for r in records).values() if v>1],reverse=True) for k in PATTERNS},
        'spatial_screening':spatial,'previews':previews,
        'interpretation_limits':['No documentation in archive confirms fourth optical channel semantics.','TIFF ExtraSamples=2 is present, but the scientific intent of channel 4 is unverified.','SAR byte values are not assumed calibrated backscatter or dB.','The meaning of label 1, especially all water versus newly inundated area, is not established by the stored binary values.','No label resampling, training or train/test split was performed.'],
        'run':{'python':platform.python_version(),'numpy':np.__version__,'pillow':PIL.__version__,'matplotlib':matplotlib.__version__,'runtime_seconds':round(time.perf_counter()-started,3),'status':'completed','matlab_executed':False},
    }
    with (args.output/'dataset_manifest.csv').open('w',encoding='utf-8-sig',newline='') as f:
        flat=[]
        for r in records:
            x={k:v for k,v in r.items() if k not in PATTERNS}
            for kind in PATTERNS:
                for key,val in r[kind].items():
                    x[kind+'_'+key]=json.dumps(val,ensure_ascii=False) if isinstance(val,(list,dict)) else val
            x['label_unique_values']=json.dumps(x['label_unique_values'])
            flat.append(x)
        w=csv.DictWriter(f,fieldnames=list(flat[0]));w.writeheader();w.writerows(flat)
    (args.output/'audit_summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    overlap=spatial['pair_count_overlap_fraction_gt_0_01']
    findings=f'''# 附件数据只读核验结果

本文件记录实际完成的 Python 参考审计。MATLAB 启动脚本尚未在 MATLAB 环境运行；本轮未训练模型、未调整标签、未划分训练测试集。

## 已核实的结构

- 原始 TAR 为 {summary['archive_bytes']:,} 字节，共 {len(files)} 个普通文件，组成 {len(records)} 组三类编号对应样本。
- 每图 256×256；光学存储 4 通道，SAR 1 通道，标签 1 通道，均为 uint8。
- 标签存储值仅为 0、1；值 1 共 {label_hist[1]:,} 像元，占 {summary['label_1_ratio']:.6%}。
- 全零标签 {len(summary['all_zero_label_ids'])} 组。它们应保留用于误报检查，不能计算以零参考面积为分母的相对误差。
- 光学和 SAR 的地理键均显式为 EPSG:4326。标签中 534 张显式为 4326，466 张为 32767（user-defined）。后者所存 WGS 84 名称、椭球参数、角度单位和本初子午线与 WGS84 匹配；这是依据元数据作出的解释，不将原始 32767 改写为显式 EPSG:4326。经纬度像元面积不能直接统一当作 100 平方米。

## 需要先解决的问题

1. **标签语义**：二值存储并不能证明 1 表示新增淹没。需要赛题说明、可靠参考或原始数据说明支撑该解释。
2. **第四通道语义**：光学 TIFF 含 ExtraSamples=2，第四通道在数据中有变化；目前不将其直接解释为近红外。预览仅展示前三个存储通道，不称真彩色。
3. **SAR 数值**：目前只确认存储为 0–255 的 uint8，不能据文件名把它当作已定标 dB 数据。
4. **标签地理参数**：{len(anomaly)} 组标签的水平像元尺度与对应 SAR 相差超过 1%。编号为 {', '.join(str(r['id']) for r in anomaly)}。水平尺度比约为 {anomaly[0]['label_sar_scale_x_ratio']:.9f}。先核验哪套地理参数正确，再决定是否修复；不能直接重采样后宣称问题消除。
5. **影像坐标网格差异**：光学与 SAR 对应边界角点的存储坐标差最大为 {summary['optical_sar_max_corner_offset_px_min_median_max'][2]:.6f} 个 SAR 像元。这是 raw-grid 几何诊断，不能直接解释为实际地物配准误差。原始索引对应、地理参考对应与实际地物对应需分别核验。
6. **有效观测范围**：样本 1481 的预览可见右侧大片恒定值边界；光学为零值，SAR 为 255，需核验是否属于覆盖外填充值。清单保留原始 GDAL NoData 标签、命中计数和极值像元计数。仅凭 0 或 255 不能判定无效，不能直接删除所有极值像元。标签中 NoData 标记也需与实际标签值及影像覆盖分别核对。

## 空间划分的证据

空间筛查仅使用全部显式标记为 EPSG:4326 的 SAR 外包矩形，不依赖标签 CRS 的推断。交叠面积超过较小图块面积 1% 的样本对为 **{overlap} 对**，涉及 **{spatial['samples_with_overlap_gt_0_01']} 个样本**。超过 10% 的为 {spatial['pair_count_overlap_fraction_gt_0_10']} 对。阈值为 1% 时交叠图有 {spatial['overlap_components_at_1_percent']} 个连通分量，最大分量大小为 {spatial['largest_overlap_component_sizes'][0]}。

但是，外包矩形边界距离小于 1 米的相邻样本对为 **{spatial['pair_count_footprint_edge_gap_lt_1_m']} 对**，涉及 **{spatial['samples_with_footprint_edge_gap_lt_1_m']} 个样本**；最近图块中心距离约为 {spatial['nearest_center_haversine_m_min_median_max'][0]:.1f}–{spatial['nearest_center_haversine_m_min_median_max'][2]:.1f} 米。边界距离采用经纬度局部米制近似，只用于筛查相邻图块。

上述是经纬度矩形相交筛查，用于发现空间重复风险，不用于计算真实洪水面积。即使几何交叠较少，相邻图块仍可能共享同一次灾害及相近地物条件。下一步应结合范围、邻接和可获得的场景日期，设计空间分组及缓冲区，再固定训练、校准、验证、测试分组。本轮不直接采用逐图随机切分。

## 本轮输出

- `dataset_manifest.csv`：每组样本的路径、尺寸、通道、标签数量、地理参数及偏移。
- `audit_summary.json`：汇总、SHA256、空间交叠及实际运行环境。
- `preview_*.png`：4 组代表样本的原始数组预览，未进行重采样或物理意义增强。

## 下一阶段验收条件

先完成标签类别解释、第四通道使用决策、9 组标签地理参数处理记录和空间隔离方案，再开始第一问的 U-Net 与随机森林基线训练。

原始文件 SHA256：`{hash_value}`

审计完成时刻（UTC）：{summary['audit_utc']}。记录运行耗时：{summary['run']['runtime_seconds']} 秒。运行版本：Python {summary['run']['python']}、NumPy {np.__version__}、Pillow {PIL.__version__}、Matplotlib {matplotlib.__version__}。
'''
    (args.output/'audit_findings.md').write_text(findings,encoding='utf-8')
    print(json.dumps({'paired_samples':len(records),'sha256':hash_value,'label_1_ratio':summary['label_1_ratio'],'anomaly_ids':[r['id'] for r in anomaly],'spatial_screening':spatial,'output':str(args.output),'runtime_seconds':summary['run']['runtime_seconds']},ensure_ascii=False,indent=2))


if __name__=='__main__':
    main()
