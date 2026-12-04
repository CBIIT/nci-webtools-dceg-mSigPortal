import { test, before, after } from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs/promises';
import os from 'node:os';
import path from 'node:path';
import { execFileSync } from 'node:child_process';
import express from 'express';
import knex from 'knex';
import {
  router,
  buildPublicMatrix,
} from '../services/api/visualization/userVisualization.js';

let folder;
let database;
let server;
let base;

before(async () => {
  folder = await fs.mkdtemp(path.join(os.tmpdir(), 'visualization-download-'));
  process.env.OUTPUT_FOLDER = folder;
  const output = path.join(folder, 'job1', 'profilerExtraction', 'output');
  await fs.mkdir(path.join(output, 'vcf_files_zip'), { recursive: true });
  await fs.writeFile(path.join(output, 'SBS.zip'), 'matrix archive');
  await fs.writeFile(
    path.join(output, 'vcf_files_zip', 'sample.zip'),
    'vcf archive'
  );
  await fs.writeFile(
    path.join(folder, 'job1', 'params.json'),
    'original state'
  );
  await fs.writeFile(
    path.join(folder, 'job1', 'profilerExtraction', 'Statistics.txt'),
    'job statistics'
  );
  await fs.writeFile(
    path.join(folder, 'job1', 'profilerExtraction', 'matrix_files_list.txt'),
    'Profile_Type,Matrix_Size,Path\nSBS,96,/x/SBS96.all\n'
  );
  database = knex({
    client: 'better-sqlite3',
    connection: { filename: ':memory:' },
    useNullAsDefault: true,
  });
  await database.schema.createTable('seqmatrix', (table) => {
    table.increments('id');
    for (const column of [
      'study',
      'strategy',
      'cancer',
      'sample',
      'profile',
      'mutationType',
    ])
      table.string(column);
    table.integer('matrix');
    table.integer('mutations');
  });
  await database('seqmatrix').insert([
    {
      study: 'Study',
      strategy: 'WGS',
      cancer: 'A',
      sample: 'same',
      profile: 'SBS',
      matrix: 96,
      mutationType: 'C>A',
      mutations: 1,
    },
    {
      study: 'Study',
      strategy: 'WGS',
      cancer: 'B',
      sample: 'same',
      profile: 'SBS',
      matrix: 96,
      mutationType: 'C>A',
      mutations: 2,
    },
    {
      study: 'Study',
      strategy: 'WGS',
      cancer: 'A',
      sample: 'tab\tsample',
      profile: 'SBS',
      matrix: 96,
      mutationType: 'C>T',
      mutations: 3,
    },
    {
      study: 'Other',
      strategy: 'WGS',
      cancer: 'A',
      sample: 'excluded',
      profile: 'SBS',
      matrix: 96,
      mutationType: 'C>A',
      mutations: 4,
    },
  ]);
  const app = express();
  app.use(express.json());
  app.locals.logger = { info() {}, error() {} };
  app.locals.connection = database;
  app.use('/api', router);
  app.use((error, req, res, next) => res.status(500).send(error.message));
  server = await new Promise((resolve) => {
    const listener = app.listen(0, '127.0.0.1', () => resolve(listener));
  });
  base = `http://127.0.0.1:${server.address().port}/api`;
});

after(async () => {
  if (server) await new Promise((resolve) => server.close(resolve));
  if (database) await database.destroy();
  if (folder) await fs.rm(folder, { recursive: true, force: true });
});

function post(endpoint, body) {
  return fetch(`${base}${endpoint}`, {
    method: 'POST',
    headers: { 'Content-Type': 'application/json' },
    body: JSON.stringify(body),
  });
}

test('lists and serves only permitted user archives', async () => {
  const response = await post('/getResults', { id: 'job1' });
  assert.equal(response.status, 200);
  assert.deepEqual((await response.json()).downloads.sort(), [
    'SBS.zip',
    'vcf_files_zip/sample.zip',
  ]);
  for (const [file, contents] of [
    ['SBS.zip', 'matrix archive'],
    ['vcf_files_zip/sample.zip', 'vcf archive'],
  ]) {
    const result = await fetch(
      `${base}/visualization/download?${new URLSearchParams({
        id: 'job1',
        file,
      })}`
    );
    const body = await result.text();
    assert.equal(result.status, 200, body);
    assert.equal(body, contents);
  }
  for (const file of [
    '../params.json',
    'vcf_files_zip/../../params.json',
    'missing.zip',
  ]) {
    const result = await fetch(
      `${base}/visualization/download?${new URLSearchParams({
        id: 'job1',
        file,
      })}`
    );
    assert.ok([400, 404].includes(result.status));
  }
  assert.equal((await post('/getResults', { id: 'missing' })).status, 404);
});

test('reads result metadata from the job folder', async () => {
  const regular = await (await post('/getResults', { id: 'job1' })).json();
  assert.equal(regular.statistics, 'job statistics');
  assert.equal(regular.matrixList.length, 1);
  assert.equal(regular.matrixList[0].Profile_Type, 'SBS');

  const traversal = await post('/getResults', { id: '../job1' });
  assert.equal(traversal.status, 400);
});

test('paginates public matrices and preserves distinct samples', async () => {
  const args = {
    study: 'Study',
    cancerType: '*ALL',
    experimentalStrategy: 'WGS',
  };
  const matrix = await buildPublicMatrix(database, args, 'SBS', 96, 2);
  assert.equal(
    matrix,
    'MutationType\tStudy_A_same\tStudy_B_same\t"tab\tsample"\nC>A\t1\t2\t\nC>T\t\t\t3\n'
  );
  const response = await post('/visualization/downloadPublic', { args });
  assert.equal(response.status, 200);
  const archive = path.join(folder, 'public.tar.gz');
  await fs.writeFile(archive, Buffer.from(await response.arrayBuffer()));
  assert.equal(
    execFileSync('tar', ['-xOzf', archive, 'SBS96.txt'], { encoding: 'utf8' }),
    matrix
  );
  const filtered = await buildPublicMatrix(
    database,
    { ...args, cancerType: 'A' },
    'SBS',
    96,
    2
  );
  assert.equal(
    filtered,
    'MutationType\tsame\t"tab\tsample"\nC>A\t1\t\nC>T\t\t3\n'
  );
  assert.equal(
    (
      await post('/visualization/downloadPublic', {
        args: { ...args, study: 'missing' },
      })
    ).status,
    404
  );
  assert.equal(
    (await post('/visualization/downloadPublic', { args: {} })).status,
    400
  );
});

test('rejects duplicate public matrix cells', async () => {
  const duplicate = {
    study: 'Duplicate',
    strategy: 'WGS',
    cancer: 'A',
    sample: 'same',
    profile: 'SBS',
    matrix: 96,
    mutationType: 'C>A',
    mutations: 1,
  };
  await database('seqmatrix').insert([duplicate, duplicate]);
  const response = await post('/visualization/downloadPublic', {
    args: { study: 'Duplicate', cancerType: 'A', experimentalStrategy: 'WGS' },
  });
  assert.equal(response.status, 500);
});

test('snapshots contain isolated state without overwriting job files', async () => {
  const userState = {
    visualization: {
      main: { source: 'user' },
      userForm: { email: 'private@example.com' },
    },
  };
  const publicState = {
    visualization: {
      main: { source: 'public' },
      userForm: { email: 'private@example.com' },
    },
  };
  for (const [name, body] of [
    ['user', { id: 'job1', snapshot: true, state: userState }],
    ['public', { snapshot: true, state: publicState }],
    [
      'exploration',
      { id: 'job1', state: { exploration: { main: { id: 'job1' } } } },
    ],
  ]) {
    const response = await post('/downloadWorkspace', body);
    assert.equal(response.status, 200);
    const archive = path.join(folder, `${name}.zip`);
    await fs.writeFile(archive, Buffer.from(await response.arrayBuffer()));
    const params = JSON.parse(
      execFileSync('unzip', ['-p', archive, 'params.json'], {
        encoding: 'utf8',
      })
    );
    if (name === 'exploration')
      assert.equal(params.exploration.main.id, 'job1');
    else assert.equal(params.visualization.userForm.email, '');
    const entries = execFileSync('unzip', ['-Z1', archive], {
      encoding: 'utf8',
    })
      .trim()
      .split('\n');
    assert.equal(entries.filter((entry) => entry === 'params.json').length, 1);
    assert.equal(
      entries.includes('profilerExtraction/output/SBS.zip'),
      name !== 'public'
    );
  }
  assert.equal(
    await fs.readFile(path.join(folder, 'job1', 'params.json'), 'utf8'),
    'original state'
  );
});

test('concurrent snapshots retain their own state', async () => {
  const requests = ['first', 'second'].map((value) =>
    post('/downloadWorkspace', {
      id: 'job1',
      snapshot: true,
      state: { visualization: { main: { source: 'user', value } } },
    })
  );
  const responses = await Promise.all(requests);
  for (const [index, response] of responses.entries()) {
    assert.equal(response.status, 200);
    const archive = path.join(folder, `concurrent-${index}.zip`);
    await fs.writeFile(archive, Buffer.from(await response.arrayBuffer()));
    const params = JSON.parse(
      execFileSync('unzip', ['-p', archive, 'params.json'], {
        encoding: 'utf8',
      })
    );
    assert.equal(params.visualization.main.value, ['first', 'second'][index]);
  }
});
