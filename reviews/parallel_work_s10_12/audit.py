import sys
sys.path.insert(0, '/Users/taozhu/.hermes/skills/cns-figure-skill/scripts')
import cns_fig1_kit as f1

for p in sys.argv[1:]:
    r = f1.audit_pdf_print(p, expected_width_mm=174)
    print(p.split('/')[-1], 'ok=', r['ok'], 'collisions=', len(r['text_collisions']),
          'line_thru=', len(r['line_through_text']), 'type3=', r['type3_count'],
          'thinnest=', r['thinnest_stroke_pt'])
    if r['errors']:
        print('  errors:', r['errors'])
    if r['warnings']:
        print('  warnings:', r['warnings'])
