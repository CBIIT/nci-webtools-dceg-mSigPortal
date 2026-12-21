import { Router } from 'express';
import { randomUUID } from 'crypto';
import fs from 'fs';
import path from 'path';
import { TarArchive, ZipArchive } from 'archiver';
import { stringify } from 'csv-stringify/sync';
import rWrapper from 'r-wrapper';
import { parseCSV } from '../general.js';
import { getExposureData, getSignatureData } from '../../query.js';
import { createCacheMiddleware } from '../../cache.js';
import { computeTreeLeafLayout } from '../../treeLeafLayoutRunner.js';
import isUUID from 'validator/lib/isUUID.js';
import { mkdirs, writeJson, isValidId, resolveWithin } from '../../utils.js';
import { getWorker } from '../../workers.js';

const r = rWrapper.async;
const env = process.env;
// must equal the client's plotSize / 2; the force simulation's output depends on it
const TREE_LEAF_RADIUS = 1000;

export async function submit(req, res, next) {
  const { id } = req.params;
  if (!isUUID(id)) return res.status(500).json('Invalid ID');

  const inputFolder = resolveWithin(env.INPUT_FOLDER, id);
  const outputFolder = resolveWithin(env.OUTPUT_FOLDER, id);
  const paramsFilePath = path.resolve(inputFolder, 'params.json');
  const statusFilePath = path.resolve(outputFolder, 'status.json');
  await mkdirs([inputFolder, outputFolder]);

  const status = {
    id,
    status: 'SUBMITTED',
    submittedAt: new Date(),
  };

  // use fargate worker if email is provided, otherwise use local worker
  const type =
    env.NODE_ENV === 'development' || !req.body?.email ? 'local' : 'fargate';
  const worker = getWorker(type);

  await writeJson(paramsFilePath, req.body);
  await writeJson(statusFilePath, status);

  worker(id, req.app, 'visualization', env);
  res.json(status);
}

async function getJobStatus(id) {
  if (!isUUID(id)) return `${id} is not a valid ID`;
  try {
    const inputFolder = resolveWithin(env.INPUT_FOLDER, id);
    const outputFolder = resolveWithin(env.OUTPUT_FOLDER, id);

    const paramsFilePath = path.resolve(inputFolder, 'params.json');
    const statusFilePath = path.resolve(outputFolder, 'status.json');
    const manifestFilePath = path.resolve(outputFolder, 'manifest.json');
    const params = await readJson(paramsFilePath);
    const status = await readJson(statusFilePath);
    const manifest = await readJson(manifestFilePath);

    return { params, status, manifest };
  } catch (error) {
    return error.message;
  }
}

export async function refresh(req, res, next) {
  const { logger } = req.app.locals;
  try {
    const id = req.params.id;
    const data = await getJobStatus(id);
    res.json(data);
  } catch (error) {
    logger.error('/refreshExtraction Error');
    next(error);
  }
}

async function* getFiles(dir) {
  const dirents = await fs.promises.readdir(dir, { withFileTypes: true });
  for (const dirent of dirents) {
    const res = path.resolve(dir, dirent.name);
    if (dirent.isDirectory()) {
      yield* getFiles(res);
    } else {
      yield res;
    }
  }
}

// transform all matrix files into a single json object
async function getMatrices(matrixFolder) {
  let files = [];
  const fileRegex = /\.(all|region)$/;
  for await (const f of getFiles(matrixFolder)) {
    if (fileRegex.test(f)) files = [...files, f];
  }
  const profileRegex = /\.([A-Z]+)\d+\.(all|region)$/;
  const matrixRegex = /\.[A-Z]+(\d+)\.(all|region)$/;

  return (
    await Promise.all(
      files.map(async (file) => {
        const profile = file.match(profileRegex)[1];
        const matrix = file.match(matrixRegex)[1];
        const data = await parseCSV(file);
        return data
          .map((e) => {
            const { MutationType, ...samples } = e;
            return Object.entries(samples).map(([sample, mutations]) => {
              const splitSample = sample.split('@');
              return {
                sample: splitSample[0],
                filter: splitSample[1] || '',
                profile,
                matrix,
                mutationType: MutationType,
                mutations,
              };
            });
          })
          .flat();
      })
    )
  ).flat();
}

function getRelativePath(paths, id = '') {
  let newPaths = {};
  const resultsPath = path.resolve(env.OUTPUT_FOLDER, id);

  Object.keys(paths).map((key) => {
    const fullPath = path.resolve(paths[key]);

    if (fullPath.includes(resultsPath))
      newPaths[key] = fullPath.replace(resultsPath, '');
  });
  return newPaths;
}

// retrieves parsed data files - modify paths if needed
async function getResultsFiles(resultsPath, id = '') {
  const statisticsPath = path.join(resultsPath, 'Statistics.txt');
  const matrixPath = path.join(resultsPath, 'matrix_files_list.txt');
  const downloadsPath = path.join(resultsPath, 'output');
  let matrixList = [];
  let statistics = '';
  let downloads = [];
  if (fs.existsSync(matrixPath)) matrixList = await parseCSV(matrixPath);
  if (fs.existsSync(statisticsPath))
    statistics = fs.readFileSync(statisticsPath, 'utf8');
  if (fs.existsSync(downloadsPath)) {
    downloads = fs
      .readdirSync(downloadsPath, { withFileTypes: true })
      .filter((file) => file.isFile() && file.name.endsWith('.zip'))
      .map((file) => file.name);
  }
  const vcfPath = path.join(downloadsPath, 'vcf_files_zip');
  if (fs.existsSync(vcfPath)) {
    downloads = [
      ...downloads,
      ...fs
        .readdirSync(vcfPath, { withFileTypes: true })
        .filter((file) => file.isFile() && file.name.endsWith('.zip'))
        .map((file) => `vcf_files_zip/${file.name}`),
    ];
  }
  // convert to relative paths
  matrixList.forEach(
    (plot) => (plot.Path = getRelativePath({ Path: plot.Path }, id).Path)
  );
  return {
    statistics: statistics,
    matrixList: matrixList,
    downloads: downloads,
  };
}

function profilerOutputDirectory(id) {
  const directory = resolveWithin(env.OUTPUT_FOLDER, id, 'profilerExtraction', 'output');
  return fs.existsSync(directory) ? directory : null;
}

async function getResults(req, res, next) {
  const { logger } = req.app.locals;
  const { id } = req.body;
  if (!isValidId(id)) return res.status(400).json('Invalid ID');
  logger.info(`/getResults: Retrieving Results for ${id}`);
  try {
    const output = profilerOutputDirectory(id);
    if (output) return res.json(await getResultsFiles(path.dirname(output), id));
  } catch (error) {
    return next(error);
  }
  logger.info('/getResults: Results not found');
  return res.status(404).json('Results not found');
}
async function wrapper(fn, args) {
  return await JSON.parse(await r('services/R/visualizeWrapper.R', fn, args));
}
// Visualization Calculation functions
async function visualizationWrapper(req, res, next) {
  const { logger } = req.app.locals;
  const id = req.body.id || randomUUID();
  const { fn, args } = req.body;
  if (!isValidId(id)) return res.status(400).json('Invalid ID');
  if (typeof fn !== 'string' || !/^[A-Za-z0-9_]+$/.test(fn)) {
    return res.status(400).json('Invalid function name');
  }

  // config info for R functions
  const rConfig = {
    prefix: env.DATA_BUCKET_PREFIX,
    bucket: env.DATA_BUCKET,
    wd: path.resolve(env.DATA_FOLDER),
  };

  // create directory for results if needed
  const savePath = path.join('output', id, 'results', fn, '/');
  await mkdirs([resolveWithin(rConfig.wd, savePath)]);

  try {
    const { scriptOutput, ...rest } = await wrapper('wrapper', {
      fn,
      args,
      config: {
        ...rConfig,
        savePath,
      },
    });
    // generate an id if getPublicData is called
    res.json({
      id: fn == 'getPublicData' ? randomUUID() : id,
      scriptOutput,
      ...rest,
    });
  } catch (err) {
    logger.error(`/visualizationWrapper: An error occurred with fn: ${fn}`);
    next(err);
  }
}

async function visualizationDownload(req, res, next) {
  const { id, file } = req.query;
  if (!isValidId(id) || typeof file !== 'string') {
    return res.status(400).end('Invalid download');
  }
  const parts = file.split('/');
  if (
    (parts.length !== 1 && (parts.length !== 2 || parts[0] !== 'vcf_files_zip')) ||
    !parts[parts.length - 1].endsWith('.zip') ||
    parts.some((part) => !part || part === '.' || part === '..' || part.includes('\\') || part.includes('\0'))
  ) {
    return res.status(400).end('Invalid download');
  }
  try {
    const output = profilerOutputDirectory(id);
    const target = output && resolveWithin(output, ...parts);
    if (!target || !fs.existsSync(target)) return res.status(404).end('Not found');
    return res.download(parts.join('/'), path.basename(target), { root: output }, (error) => {
      if (error && !res.headersSent) next(error);
      else if (error) res.destroy(error);
    });
  } catch (error) {
    return next(error);
  }
}

function publicMatrixQuery(connection, { study, cancerType, experimentalStrategy }) {
  const query = connection('seqmatrix').where({ study, strategy: experimentalStrategy });
  if (cancerType !== '*ALL' && cancerType !== 'PanCancer') query.where({ cancer: cancerType });
  return query;
}

async function buildPublicMatrix(connection, args, profile, matrix, batchSize = 50000) {
  const samples = new Map();
  const sampleCancers = new Map();
  const mutations = new Map();
  let lastId = 0;
  let rows;
  do {
    rows = await publicMatrixQuery(connection, args)
      .select('id', 'sample', 'cancer', 'mutationType', 'mutations')
      .where({ profile, matrix })
      .andWhere('id', '>', lastId)
      .orderBy('id')
      .limit(batchSize);
    for (const row of rows) {
      const sampleKey = JSON.stringify([row.cancer, row.sample]);
      samples.set(sampleKey, { sample: row.sample, cancer: row.cancer });
      if (!sampleCancers.has(row.sample)) sampleCancers.set(row.sample, new Set());
      sampleCancers.get(row.sample).add(row.cancer);
      if (!mutations.has(row.mutationType)) mutations.set(row.mutationType, new Map());
      const values = mutations.get(row.mutationType);
      if (values.has(sampleKey)) throw new Error('Duplicate public matrix entries');
      values.set(sampleKey, row.mutations);
      lastId = row.id;
    }
  } while (rows.length === batchSize);

  const sampleKeys = [...samples.keys()];
  const names = sampleKeys.map((key) => {
    const { sample, cancer } = samples.get(key);
    return sampleCancers.get(sample).size > 1 ? `${args.study}_${cancer}_${sample}` : sample;
  });
  if (new Set(names).size !== names.length) throw new Error('Public sample names are ambiguous');
  return stringify(
    [
      ['MutationType', ...names],
      ...[...mutations].map(([mutationType, values]) => [
        mutationType,
        ...sampleKeys.map((key) => values.get(key) ?? ''),
      ]),
    ],
    { delimiter: '\t' }
  );
}

function appendArchiveEntry(archive, res, contents, name) {
  return new Promise((resolve, reject) => {
    const cleanup = () => {
      archive.off('entry', onEntry);
      archive.off('error', onError);
      res.off('close', onClose);
    };
    const onEntry = () => { cleanup(); resolve(true); };
    const onError = (error) => { cleanup(); reject(error); };
    const onClose = () => { cleanup(); resolve(false); };
    archive.once('entry', onEntry);
    archive.once('error', onError);
    res.once('close', onClose);
    archive.append(contents, { name });
  });
}

async function visualizationDownloadPublic(req, res, next) {
  const args = req.body?.args;
  if (!args || !['study', 'cancerType', 'experimentalStrategy'].every(
    (key) => typeof args[key] === 'string' && args[key].trim().length > 0
  )) return res.status(400).end('Invalid public selection');
  const connection = req.app.locals.connection;
  let archive;
  let failed = false;
  const fail = (error) => {
    if (failed || res.destroyed) return;
    failed = true;
    if (archive) archive.abort();
    if (res.headersSent) res.destroy(error);
    else next(error);
  };
  try {
    const profiles = await publicMatrixQuery(connection, args)
      .distinct('profile', 'matrix')
      .orderBy('profile')
      .orderBy('matrix');
    if (!profiles.length) return res.status(404).end('Public data not found');
    archive = new TarArchive({ gzip: true, gzipOptions: { level: 6 } });
    archive.on('error', fail);
    res.on('close', () => {
      if (!res.writableFinished) archive.abort();
    });
    res.attachment('visualization-matrices.tar.gz');
    archive.pipe(res);
    const names = new Set();
    for (const { profile, matrix } of profiles) {
      if (res.destroyed) return;
      const filename = `${String(profile).replace(/[^A-Za-z0-9_-]/g, '_')}${matrix}.txt`;
      if (names.has(filename) || !/^[A-Za-z0-9_-]+\.txt$/.test(filename)) {
        throw new Error('Invalid public matrix name');
      }
      names.add(filename);
      const contents = await buildPublicMatrix(connection, args, profile, matrix);
      if (res.destroyed) return;
      if (!(await appendArchiveEntry(archive, res, contents, filename))) return;
    }
    await archive.finalize();
  } catch (error) {
    fail(error);
  }
}

async function downloadWorkspace(req, res, next) {
  const { logger } = req.app.locals;
  logger.info(`/visualization/downloadWorkspace`);
  const { state, id, snapshot } = req.body;
  if (!state || typeof state !== 'object' || Array.isArray(state)) {
    return res.status(400).end('Invalid state');
  }
  const publicSnapshot = snapshot === true && !id && state.visualization?.main?.source === 'public';
  if (!publicSnapshot && !isValidId(id)) return res.status(400).end('Invalid ID');
  const session = publicSnapshot ? null : resolveWithin(env.OUTPUT_FOLDER, id);
  try {
    if (session && !(await fs.promises.lstat(session)).isDirectory()) {
      return res.status(404).end('Not found');
    }
    const safeState = state.visualization?.userForm
      ? {
          ...state,
          visualization: {
            ...state.visualization,
            userForm: { ...state.visualization.userForm, email: '' },
          },
        }
      : state;
    const archive = new ZipArchive({ zlib: { level: 6 } });
    let failed = false;
    const fail = (error) => {
      if (failed || res.destroyed) return;
      failed = true;
      archive.abort();
      if (res.headersSent) res.destroy(error);
      else next(error);
    };
    archive.on('error', fail);
    res.on('close', () => {
      if (!res.writableFinished) archive.abort();
    });
    res.attachment(snapshot ? 'visualization-snapshot.zip' : 'workspace.zip');
    archive.pipe(res);
    archive.append(JSON.stringify(safeState), { name: 'params.json' });
    if (session) {
      archive.directory(session, false, (entry) => entry.name === 'params.json' ? false : entry);
    }
    await archive.finalize().catch(fail);
  } catch (error) {
    if (error.code === 'ENOENT' || error.code === 'ENOTDIR') return res.status(404).end('Not found');
    if (res.headersSent) res.destroy(error);
    else next(error);
  }
}

async function getPublicTreeLeafData(req, res, next) {
  try {
    const { connection } = req.app.locals;
    let { study, strategy, cancer, signatureSetName, profile, matrix } =
      req.body;
    const combine = Boolean(req.body.combine && req.body.userId);
    if (typeof study !== 'string' || !study) {
      return res.status(400).json('A study is required for public data');
    }
    const pickNotNull = (obj, nulls = [null, undefined, '']) =>
      Object.fromEntries(
        Object.entries(obj).filter(([_, v]) => !nulls.includes(v))
      );

    // determine signature set names from profile and matrix (e.g. SBS96 -> *_SBS96)
    const signatureSetNames = await connection
      .select('signatureSetName')
      .from('exposure')
      .where({ study })
      .andWhere('signatureSetName', 'like', `%${profile + matrix}`);

    const signatureSetNameValues = signatureSetNames.map(
      (s) => s.signatureSetName
    );
    if (
      !signatureSetName ||
      !signatureSetNameValues.includes(signatureSetName)
    ) {
      signatureSetName = signatureSetNameValues[0];
    }

    const [exposureData, signatureRows, seqmatrixData] = await Promise.all([
      // per-sample calculations in R, so restricting to the selected cancer doesn't change results
      getExposureData(
        connection,
        pickNotNull({ study, strategy, cancer, signatureSetName }),
        ['sample', 'cancer', 'signatureName', 'exposure'],
        1e8
      ),
      // only checked for existence; R's getTreeLeaf doesn't use signature data
      getSignatureData(
        connection,
        // a de novo set name can be reused by other studies, so scope by study like every other query
        pickNotNull({
          strategy,
          signatureSetName,
          study: `Reference;${study}`,
        }),
        ['signatureName'],
        1
      ),
      connection
        .select(
          'sample',
          'mutationType',
          'mutations',
          connection.raw('concat(profile, matrix) as "profileMatrix"')
        )
        .from('seqmatrix')
        .where(pickNotNull({ study, strategy, cancer, profile, matrix })),
    ]);

    if (
      !exposureData?.length ||
      !seqmatrixData?.length ||
      !signatureRows?.length
    ) {
      const missing = [
        !exposureData?.length && 'exposure',
        !seqmatrixData?.length && 'seqmatrix',
        !signatureRows?.length && 'signature',
      ].filter(Boolean);
      throw new Error(
        `The selected study does not provide ${missing.join(' and ')} data`
      );
    }

    const estimatedMutations = connection
      .select(
        'e.cancer',
        'e.sample',
        'mutationType',
        connection.raw('SUM(contribution * exposure) as estimated')
      )
      .from('signature as s')
      .innerJoin('exposure as e', function () {
        this.on('s.strategy', '=', 'e.strategy')
          .andOn('s.signatureSetName', '=', 'e.signatureSetName')
          .andOn('s.signatureName', '=', 'e.signatureName');
      })
      .where(
        pickNotNull({
          'e.study': study,
          'e.strategy': strategy,
          'e.cancer': cancer,
          's.profile': profile,
          's.matrix': matrix,
          's.signatureSetName': signatureSetName,
        })
      )
      // a de novo set name can be reused by other studies, so scope the signature side too
      .whereIn('s.study', ['Reference', study])
      .andWhere('exposure', '>', 0)
      .groupBy('e.cancer', 'e.sample', 'mutationType');

    const mutations = connection('seqmatrix as s')
      .select(
        's.study',
        's.strategy',
        's.cancer',
        's.sample',
        's.profile',
        's.matrix',
        's.mutationType',
        connection.raw('cast(s.mutations as bigint) as mutations'),
        connection.raw(`cast(floor(a.estimated) as bigint) as estimated`)
        // connection.raw(`1.0 * s.mutations * a.estimated as mutations_estimated`),
        // connection.raw(`1.0 * s.mutations * s.mutations as mutations2`), // we need to materialize these columns types to avoid underflow/overflow when calculating cosine similarity
        // connection.raw(`1.0 * a.estimated * a.estimated as estimated2`),
      )
      .join('estimated_mutations as a', function () {
        this.on('s.mutationType', '=', 'a.mutationType')
          .andOn('s.sample', '=', 'a.sample')
          .andOn('s.cancer', '=', 'a.cancer');
      })
      .where(
        pickNotNull({
          's.study': study,
          's.strategy': strategy,
          's.cancer': cancer,
          's.profile': profile,
          's.matrix': matrix,
        })
      );

    const cosineSimilarityQuery = connection
      .with('estimated_mutations', estimatedMutations)
      .with('mutations', mutations)
      .select(
        'b.cancer',
        'b.sample',
        connection.raw('SUM(b.mutations * b.estimated) as numerator'),
        connection.raw('SUM(b.mutations * b.mutations) as denominator1'),
        connection.raw('SUM(b.estimated * b.estimated) as denominator2')
      )
      .from('mutations as b')
      .groupBy('b.cancer', 'b.sample');

    const [results, cosineSimilarityData] = await Promise.all([
      combine
        ? getUserSeqmatrixData(req, req.body.userId, profile, matrix).then(
            (userSeqmatrixData) =>
              wrapper('wrapper', {
                fn: 'getTreeLeafCombined',
                args: { exposureData, seqmatrixData, userSeqmatrixData },
              })
          )
        : wrapper('wrapper', {
            fn: 'getTreeLeaf',
            args: { exposureData, seqmatrixData },
          }),
      cosineSimilarityQuery,
    ]);

    // todo: execute this in the database (requires that we resolve underflow/overflow issues)
    const cosineSimilarityMap = new Map();
    for (const curr of cosineSimilarityData) {
      cosineSimilarityMap.set(
        curr.sample,
        +curr.numerator /
          (Math.sqrt(+curr.denominator1) * Math.sqrt(curr.denominator2))
      );
    }

    for (let record of results.output?.attributes || []) {
      if (record.Source === 'User') continue;
      record.Cosine_similarity = cosineSimilarityMap.get(record.Sample) || 0;
    }

    const params = {
      study,
      strategy,
      cancer,
      signatureSetName,
      profile,
      matrix,
      combine,
    };
    const { hierarchy, attributes } = results.output || {};
    if (!hierarchy || !attributes) {
      // R returned an error/uncaughtError; let the client surface it as-is
      res.locals.skipCache = true;
      return res.json({ output: { ...results.output, params } });
    }

    const mutationsBySample = new Map(
      attributes.map((record) => [String(record.Sample), record.Mutations])
    );
    const { nodes, links } = await computeTreeLeafLayout({
      data: hierarchy,
      mutations: mutationsBySample,
      radius: TREE_LEAF_RADIUS,
    });

    res.json({ output: { attributes, nodes, links, params } });
  } catch (error) {
    console.log(error);
    next(error);
  }
}

async function getUserSeqmatrixData(req, userId, profile, matrix) {
  const connection = req.app.locals.sqlite(userId, 'local');
  const seqmatrixData = await connection
    .select('*', connection.raw('profile || matrix as profileMatrix'))
    .from('seqmatrix')
    .where({ profile })
    .andWhere(function () {
      // matrix may be stored as integer or string depending on import path
      this.where('matrix', matrix).orWhere('matrix', String(matrix));
    });
  if (!seqmatrixData?.length) {
    throw new Error(`No SBS96 seqmatrix data found for user session ${userId}`);
  }
  return seqmatrixData;
}

async function getUserTreeLeafData(req, res, next) {
  const { logger } = req.app.locals;
  try {
    const { userId, profile = 'SBS', matrix = 96 } = req.body;
    if (!userId) {
      throw new Error('Missing userId for user tree leaf data');
    }

    const seqmatrixData = await getUserSeqmatrixData(
      req,
      userId,
      profile,
      matrix
    );

    logger.info('[treeLeaf/user] request', {
      userId,
      profile,
      matrix,
      rows: seqmatrixData.length,
    });

    const results = await wrapper('wrapper', {
      fn: 'getTreeLeafUser',
      args: { seqmatrixData },
    });

    if (results?.output?.error || results?.output?.uncaughtError) {
      logger.error('[treeLeaf/user] R error', {
        userId,
        error: results.output.error || results.output.uncaughtError,
      });
      results.output.params = { userId, profile, matrix };
      return res.json({ output: results.output });
    }

    const { hierarchy, attributes } = results.output;
    const mutationsBySample = new Map(
      attributes.map((record) => [String(record.Sample), record.Mutations])
    );
    const { nodes, links } = await computeTreeLeafLayout({
      data: hierarchy,
      mutations: mutationsBySample,
      radius: TREE_LEAF_RADIUS,
    });

    res.json({
      output: {
        attributes,
        nodes,
        links,
        params: { userId, profile, matrix },
      },
    });
  } catch (error) {
    logger.error('[treeLeaf/user] failed', {
      userId: req.body?.userId,
      profile: req.body?.profile,
      matrix: req.body?.matrix,
      error,
    });
    next(error);
  }
}

// user and combined results are not cached
function routeUserTreeLeaf(req, res, next) {
  if (req.body.combine && req.body.userId) {
    return getPublicTreeLeafData(req, res, next);
  }
  if (req.body.userId || req.body.source === 'user') {
    return getUserTreeLeafData(req, res, next);
  }
  next();
}

const router = Router();
router.post('/submitVisualization{/:id}', submit);
router.post('/getResults', getResults);
router.post('/visualizationWrapper', visualizationWrapper);
router.get('/visualization/download', visualizationDownload);
router.post('/visualization/downloadPublic', visualizationDownloadPublic);
router.post('/downloadWorkspace', downloadWorkspace);
router.post(
  '/treeLeaf',
  routeUserTreeLeaf,
  createCacheMiddleware((req) =>
    [
      'treeLeaf',
      req.body.study,
      req.body.strategy,
      req.body.cancer,
      req.body.signatureSetName,
      req.body.profile,
      req.body.matrix,
    ].join(':')
  ),
  getPublicTreeLeafData
);

export {
  router,
  getFiles,
  getMatrices,
  getRelativePath,
  getResultsFiles,
  wrapper,
  visualizationWrapper,
  visualizationDownload,
  visualizationDownloadPublic,
  buildPublicMatrix,
  downloadWorkspace,
};
