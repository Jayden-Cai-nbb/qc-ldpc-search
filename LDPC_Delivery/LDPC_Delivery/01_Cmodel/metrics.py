"""Metrics use original information-bit Eb/N0 and measured, completed points."""
import math


def uncoded_ber(db):
    return 0.5 * math.erfc(math.sqrt(10 ** (db / 10)))


def uncoded_db(ber):
    if not 0 < ber < 0.5:
        return None
    lo, hi = -100.0, 40.0
    for _ in range(100):
        mid = (lo + hi) / 2
        if uncoded_ber(mid) > ber:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def point_gain(point, min_error_frames=10):
    min_error_frames = max(1, min_error_frames)
    ber = point.get('ber')
    if (point.get('event') != 'point_done' or point.get('benchmark')
            or point.get('frame_errors', 0) < min_error_frames or ber is None):
        return None
    reference = uncoded_db(ber)
    return None if reference is None else reference - point['ebn0_db']


def target_gain(points, target=1e-5, min_error_frames=10):
    """No extrapolation, smoothing, use of zero errors, or pooling of runs."""
    min_error_frames = max(1, min_error_frames)
    reference = uncoded_db(target)
    if reference is None:
        raise ValueError('目标 BER 必须在 0 与 0.5 之间')
    valid = sorted((p for p in points if p.get('event') == 'point_done'
                    and not p.get('benchmark') and p.get('ber') is not None),
                   key=lambda p: p['ebn0_db'])
    for p in valid:
        if p['ber'] == target and p['frame_errors'] >= min_error_frames:
            return {'ebn0_db': p['ebn0_db'], 'gain_db': reference-p['ebn0_db'],
                    'status': '实测点', 'bracket': [p['ebn0_db'], p['ebn0_db']]}
    candidates, insufficient = [], False
    for a, b in zip(valid, valid[1:]):
        if a['ber'] > target > b['ber']:
            if b['ber'] <= 0 or min(a['frame_errors'], b['frame_errors']) < min_error_frames:
                insufficient = True
                continue
            t = (math.log(target)-math.log(a['ber'])) / (math.log(b['ber'])-math.log(a['ber']))
            db = a['ebn0_db'] + t*(b['ebn0_db']-a['ebn0_db'])
            candidates.append({'ebn0_db': db, 'gain_db': reference-db, 'status': '对数插值',
                               'bracket': [a['ebn0_db'], b['ebn0_db']]})
    if len(candidates) == 1:
        return candidates[0]
    reason = '多个交点，需补数据' if len(candidates) > 1 else ('交点附近统计不足' if insufficient else '尚未跨越目标 BER')
    return {'ebn0_db': None, 'gain_db': None, 'status': reason, 'bracket': None}


def ber_text(point):
    if point.get('ber') is None:
        return '—'
    return '0（未观测到误码）' if point['ber'] == 0 else f"{point['ber']:.3e}"


def ber_curve(points):
    """Zero-error frames produce gaps, never floor markers or connecting lines."""
    ordered = sorted(points, key=lambda p: p['ebn0_db'])
    xs, ys = [], []
    for point in ordered:
        ber = point.get('ber')
        visible = (point.get('event') == 'point_done' and not point.get('benchmark')
                   and point.get('frames', 0) > 0 and point.get('frame_errors', 0) > 0
                   and isinstance(ber, (int, float)) and math.isfinite(ber) and 0 < ber <= 1)
        xs.append(point['ebn0_db'])
        ys.append(ber if visible else float('nan'))
    return xs, ys
