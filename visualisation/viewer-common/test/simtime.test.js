import { test } from 'node:test';
import assert from 'node:assert/strict';
import { parseStartTime, isoUtc, inputValueUtc, longitudeOffset, offsetLabel, formatDate, validZone,
         dateAt } from '../js/simtime.js';

const U = (...a) => Date.UTC(...a);

test('parseStartTime: as the model\'s --start-time (FO.parse_start_time, test/test_start_time.jl S1)', () => {
  assert.equal(parseStartTime('2005-01-07T00:00Z'), U(2005, 0, 7));
  assert.equal(parseStartTime('2005-01-07T00:00:00Z'), U(2005, 0, 7));
  assert.equal(parseStartTime('2005-01-07T00:00:00UTC'), U(2005, 0, 7));
  assert.equal(parseStartTime('2005-01-07 12:30z'), U(2005, 0, 7, 12, 30));
  assert.equal(parseStartTime('2005-01-07'), U(2005, 0, 7));
  assert.equal(parseStartTime('2005-01-07T01:00+01:00'), U(2005, 0, 7));
  assert.equal(parseStartTime('2005-01-07T00:30+0100'), U(2005, 0, 6, 23, 30));
  assert.equal(parseStartTime('2005-01-06T19:00-05'), U(2005, 0, 7));
  assert.equal(parseStartTime('2005-01-07T05:30+05:30'), U(2005, 0, 7));
  assert.equal(parseStartTime('2005-01-07T00:00:01.25Z'), U(2005, 0, 7, 0, 0, 1, 250));
  assert.equal(parseStartTime('2005-01-07T00:00:59.9996Z'), U(2005, 0, 7, 0, 1));
  for (const bad of ['2005-01-07T00:00', '2005-02-30T00:00Z', '2005-01-07T24:00Z', '2005-01-07T00:00+15:00',
                     '07/01/2005', '', '2005-01-07T00:00Zulu', '2005-1-7T00:00Z', null, 42]) {
    assert.equal(parseStartTime(bad), null, String(bad));
  }
  // the viewer's own inputs are labelled UTC
  assert.equal(parseStartTime('2005-01-07T00:00', { assumeUtc: true }), U(2005, 0, 7));
  assert.equal(parseStartTime('2005-01-07T06:00:30', { assumeUtc: true }), U(2005, 0, 7, 6, 0, 30));
  assert.equal(parseStartTime('2004-02-29T00:00Z'), U(2004, 1, 29));
  assert.equal(parseStartTime('2005-02-29T00:00Z'), null);
});

test('isoUtc: the model\'s stored form (FO.format_start_time); inputValueUtc', () => {
  assert.equal(isoUtc(U(2005, 0, 7)), '2005-01-07T00:00:00Z');
  assert.equal(isoUtc(U(2005, 0, 7, 0, 0, 1, 250)), '2005-01-07T00:00:01.250Z');
  for (const s of ['2005-01-07T00:00:00Z', '1999-12-31T23:59:59.001Z']) assert.equal(isoUtc(parseStartTime(s)), s);
  assert.equal(inputValueUtc(U(2005, 0, 7, 13, 5, 9, 600)), '2005-01-07T13:05:10');
  assert.equal(inputValueUtc(U(2005, 0, 7, 22)), '2005-01-07T22:00');            // (no seconds field)
});

test('formatDate: UTC, an IANA zone (daylight saving), a fixed offset', () => {
  const t = U(2005, 0, 7, 0, 0, 0);
  assert.equal(formatDate(t), '2005-01-07 00:00 UTC');
  assert.equal(formatDate(t + 61000, 'UTC', { seconds: true }), '2005-01-07 00:01:01 UTC');
  assert.equal(formatDate(NaN), '–');
  assert.match(formatDate(t, 'Europe/London'), /^2005-01-07 00:00 (GMT|UTC)$/);
  assert.match(formatDate(U(2005, 6, 7, 12), 'Europe/London'), /^2005-07-07 13:00 (BST|GMT\+1)$/);
  assert.match(formatDate(t, 'Pacific/Auckland'), /^2005-01-07 13:00 (NZDT|GMT\+13)$/);
  assert.equal(formatDate(U(2005, 0, 6, 23, 30), { offset: 60 }), '2005-01-07 00:30 UTC+1');
  assert.equal(formatDate(t, { offset: -330, label: 'X' }, { seconds: true }), '2005-01-06 18:30:00 X');
});

test('longitudeOffset, offsetLabel, validZone, dateAt', () => {
  assert.equal(longitudeOffset(-2.93), 0);
  assert.equal(longitudeOffset(172.64), 720);
  assert.equal(longitudeOffset(-105.2), -420);
  assert.equal(longitudeOffset(8), 60);
  assert.equal(offsetLabel(60), '+01:00');
  assert.equal(offsetLabel(-330), '−05:30');
  assert.equal(offsetLabel(60, { short: true }), 'UTC+1');
  assert.equal(offsetLabel(0, { short: true }), 'UTC');
  assert.equal(offsetLabel(-330, { short: true }), 'UTC−5:30');
  assert.ok(validZone('Europe/London'));
  assert.ok(!validZone('Not/AZone'));
  assert.equal(dateAt(U(2005, 0, 7), 3600), U(2005, 0, 7, 1));
  assert.equal(dateAt(null, 3600), null);
  assert.equal(dateAt(U(2005, 0, 7), NaN), null);
});
