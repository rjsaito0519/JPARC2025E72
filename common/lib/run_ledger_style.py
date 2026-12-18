"""Presentation rules restricted to machine-owned ledger cells."""
from .google_sheets_ledger import column_name

MARKER = 'e72_ledger_style_v1'
STATUS_COLUMNS = ('較正状態', 'Hodo', 'BcIn', 'BcOut', 'D5', '解析状態')
GROUP_COLUMNS = ('Hodoグループ',)
PALETTE = {
    'red': (252, 220, 220), 'blue': (219, 234, 254), 'yellow': (255, 239, 190),
    'green': (215, 239, 216), 'gray': (238, 238, 238),
    'no_data': (217, 217, 217), 'quality_review': (244, 212, 220),
    'physics': (230, 221, 248), 'calibration': (206, 239, 236), 'white': (255, 255, 255),
}


#_____________________________________________________________________________
def color(name):
    return dict(zip(('red', 'green', 'blue'), [min(1.0, (value+0.5)/255) for value in PALETTE[name]]))


#_____________________________________________________________________________
def rules_for(sheet_id, headers, row_count=1000):
    rules = []
    def add(column, predicate, shade, *, mirror=None, targets=None):
        columns = list(targets) if targets is not None else ([column] if mirror is None else [column, mirror])
        rules.append({'ranges': [{'sheetId': sheet_id, 'startRowIndex': 1, 'endRowIndex': row_count,
                                 'startColumnIndex': target, 'endColumnIndex': target+1} for target in columns],
                      'booleanRule': {'condition': {'type': 'CUSTOM_FORMULA', 'values': [
                          {'userEnteredValue': f'=AND(N("{MARKER}")=0,{predicate})'}]},
                          'format': {'backgroundColor': color(shade)}}})
    tag_cell = '$'+column_name(headers.index('タグ'))+'2'
    no_data = f'REGEXMATCH(TO_TEXT({tag_cell}),"(^|;\\s*)データなし(\\s*;|$)")'
    unavailable = f'OR({no_data},REGEXMATCH(TO_TEXT({tag_cell}),"(^|;\\s*)使用不可(\\s*;|$)"))'
    # Source/human memos can explicitly identify unusable data without tags.
    # "Not junk", seen in the source ledger, is not an exclusion.
    non_exclusion = "(^|[^a-z])(not|no)[ _-]+(a[ _-]+)?(dummy|junk)([^a-z]|$)"
    explicit_unusable = []
    for name in ('タグ', 'メモ', '元シートメモ', 'タイトル'):
        cell = '$'+column_name(headers.index(name))+'2'
        cleaned = f'REGEXREPLACE(LOWER(TO_TEXT({cell})),"{non_exclusion}"," ")'
        explicit_unusable.append(f'REGEXMATCH({cleaned},"(^|[^a-z])(dummy|junk)([^a-z]|$)")')
    unavailable = f'OR({unavailable},{",".join(explicit_unusable)})'
    # Event-slip data stay excluded from calibration but remain valuable
    # diagnostic samples, so their quality colour overrides unusable/junk.
    slip_pattern = "(?i)(^|[^a-z])(event[ _-]*slip|イベントスリップ)([^a-z]|$)"
    slip_checks = [f'REGEXMATCH(TO_TEXT({col}2),"{slip_pattern}")'
                   for col in ('$'+column_name(headers.index(name))
                               for name in ('タグ', 'メモ', '元シートメモ', 'タイトル'))]
    event_slip = f'OR({",".join(slip_checks)})'
    unavailable = f'OR({no_data},AND(NOT({event_slip}),{unavailable}))'
    add(headers.index('run_key'), unavailable, 'no_data',
        targets=[headers.index(header) for header in ('run_key', 'run番号', 'タイトル')])
    # Data quality is independent of calibration approval and exclusions.
    tag = lambda word: f'REGEXMATCH(TO_TEXT({tag_cell}),"(^|;\\s*){word}(\\s*;|$)")'
    quality_pattern = ("(?i)(^|[^a-z])(event[ _-]*slip|busy|"
                       "(tpc[ _-]*daq|daq|vme[0-9]*)[ _-]*(problem|error)|"
                       "イベントスリップ|データ異常)([^a-z]|$)")
    warnings = [f'REGEXMATCH(TO_TEXT({col}2),"{quality_pattern}")'
                for col in ('$'+column_name(headers.index(name))
                            for name in ('タグ', 'メモ', '元シートメモ', 'タイトル'))]
    quality_review = (f'OR({event_slip},{tag("品質要確認")},'
                      f'AND(NOT({tag("品質確認済み")}),OR({",".join(warnings)})))')
    add(headers.index('run_key'), quality_review, 'quality_review',
        targets=[headers.index(header) for header in ('run_key', 'run番号', 'タイトル')])
    for header in STATUS_COLUMNS:
        column = headers.index(header)
        cell = ('$' if header == '較正状態' else '')+column_name(column)+'2'
        for pattern, shade in [
            ('^(失敗|状態不整合)', 'red'),
            ('^(実行中|待機中|処理完了・Hodo実行中)', 'blue'),
            ('^(参照値の版不一致・要確認|保留|停止|未完了|最終確認待ち|処理完了・|承認記録あり|承認対象差分あり|未確認|対象工程の処理完走|警告付き手動採用)', 'yellow'),
            ('^(較正完了|対象範囲の承認済み|自動処理完了（承認不要）)', 'green'),
            ('^(未連携|工程別の記録あり)', 'gray'),
        ]:
            add(column, f'REGEXMATCH(TO_TEXT({cell}),"{pattern}")', shade,
                mirror=headers.index('run_key') if header == '較正状態' else None)
    group_cell = column_name(headers.index('Hodoグループ'))+'2'
    add(headers.index('Hodoグループ'), f'LEN(TO_TEXT({group_cell}))>0', 'calibration')
    usage_cell = '$'+column_name(headers.index('用途'))+'2'
    for usage, shade in [('Physics', 'physics'), ('較正', 'calibration'), ('その他', 'white'), ('不明', 'gray')]:
        for header in ('run番号', 'タイトル'):
            add(headers.index(header), f'{usage_cell}="{usage}"', shade)
    return rules


#_____________________________________________________________________________
def owned(rule):
    return any(MARKER in str(value.get('userEnteredValue', ''))
               for value in rule.get('booleanRule', {}).get('condition', {}).get('values', []))


#_____________________________________________________________________________
def signature(rule):
    boolean = rule['booleanRule']
    rgb = boolean['format'].get('backgroundColor', {})
    ranges = [dict(sheetId=0, startRowIndex=0, startColumnIndex=0) | region for region in rule['ranges']]
    return (ranges, boolean['condition'], tuple(int(rgb.get(key, 0)*255+0.001) for key in ('red', 'green', 'blue')))


#_____________________________________________________________________________
def apply_style(client, title):
    document = client.metadata()
    sheet = next(row for row in document['sheets'] if row['properties']['title'] == title)
    from .google_sheets_ledger import read_table
    table = read_table(client.read(title))
    headers = table['headers']
    sheet_id = sheet['properties']['sheetId']
    desired = rules_for(sheet_id, headers, sheet['properties']['gridProperties']['rowCount'])
    existing = sheet.get('conditionalFormats', [])
    if [signature(rule) for rule in existing if owned(rule)] == [signature(rule) for rule in desired]:
        return False
    requests = [{'deleteConditionalFormatRule': {'sheetId': sheet_id, 'index': index}}
                for index in reversed(range(len(existing))) if owned(existing[index])]
    requests += [{'addConditionalFormatRule': {'rule': rule, 'index': index}}
                 for index, rule in enumerate(desired)]
    for header, width in [('run番号', 95), ('開始', 175), ('終了', 175), ('所要時間', 95),
                         ('粒子', 90), ('運動量(原文)', 125), ('タイトル', 560),
                         *((header, 185) for header in STATUS_COLUMNS), *((header, 220) for header in GROUP_COLUMNS)]:
        column = headers.index(header)
        requests += [
            {'updateDimensionProperties': {
                'range': {'sheetId': sheet_id, 'dimension': 'COLUMNS', 'startIndex': column, 'endIndex': column+1},
                'properties': {'pixelSize': width}, 'fields': 'pixelSize'}},
            {'repeatCell': {'range': {'sheetId': sheet_id, 'startColumnIndex': column, 'endColumnIndex': column+1},
                            'cell': {'userEnteredFormat': {'wrapStrategy': 'WRAP', 'verticalAlignment': 'TOP'}},
                            'fields': 'userEnteredFormat.wrapStrategy,userEnteredFormat.verticalAlignment'}},
        ]
    requests.append({'autoResizeDimensions': {'dimensions': {
        'sheetId': sheet_id, 'dimension': 'ROWS', 'startIndex': 0, 'endIndex': table['last_row']}}})
    client.request('POST', ':batchUpdate', {'requests': requests})
    observed = next(row for row in client.metadata()['sheets'] if row['properties']['title'] == title)
    if [signature(rule) for rule in observed.get('conditionalFormats', []) if owned(rule)] != [signature(rule) for rule in desired]:
        raise RuntimeError('Ledger formatting was not confirmed; retry sync')
    return True
