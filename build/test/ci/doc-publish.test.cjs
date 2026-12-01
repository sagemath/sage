const assert = require('node:assert/strict');
const {readFileSync} = require('node:fs');
const {resolve} = require('node:path');
const {test} = require('node:test');

// Run the workflow's inline script against GitHub API fixtures.
const workflow = readFileSync(resolve(__dirname, '../../../.github/workflows/doc-publish.yml'), 'utf8');
const step = workflow.split(/^      - /m).find(block => /^        id: source-run-info$/m.test(block));
const script = step?.split('          script: |\n')[1];
assert.ok(script, 'The preview destination must be resolved by the tested inline script');
const AsyncFunction = Object.getPrototypeOf(async () => {}).constructor;
const resolveDestination = new AsyncFunction('github', 'context', 'core', script);

const repository = {id: 597660615};
const fork = {id: 1429019321, owner: {login: 'c-lameron'}};

// A real fork run that built its documentation but skipped deployment (#43268).
const sourceRun = {
  id: 46465501992,
  event: 'pull_request',
  head_repository: fork,
  head_branch: 'add-hadamard-constructions-eklo2026',
  head_sha: '72303c516bba9f29a6e7a5705d2e6c8545248888',
  pull_requests: [],
};
const pullRequest = {
  number: 43184,
  state: 'open',
  base: {repo: repository},
  head: {repo: fork, ref: sourceRun.head_branch, sha: sourceRun.head_sha},
};
const preview = {
  alias: 'doc-pr-43184',
  pullRequestNumber: 43184,
  sourceHeadSha: sourceRun.head_sha,
};

async function destination({run = {}, listed = [], fetched = {}} = {}) {
  const output = {};
  const notices = [];
  const calls = [];
  await resolveDestination({
    rest: {pulls: {
      list: 'pulls.list',
      get: async args => {
        calls.push(['get', args]);
        assert.ok(Object.hasOwn(fetched, args.pull_number), 'Unexpected PR lookup');
        return {data: fetched[args.pull_number]};
      },
    }},
    paginate: async (method, args) => {
      assert.equal(method, 'pulls.list');
      calls.push(['list', args]);
      return listed;
    },
  }, {
    repo: {owner: 'sagemath', repo: 'sage'},
    payload: {repository, workflow_run: {...sourceRun, ...run}},
  }, {
    setOutput: (key, value) => { output[key] = value; },
    notice: message => { notices.push(message); },
  });
  return {output, notices, calls};
}

test('resolve a fork PR when workflow_run.pull_requests is empty', async () => {
  const result = await destination({listed: [pullRequest]});
  assert.deepEqual(result.output, preview);
  assert.deepEqual(result.calls, [['list', {
    owner: 'sagemath', repo: 'sage', state: 'open',
    head: 'c-lameron:add-hadamard-constructions-eklo2026', per_page: 100,
  }]]);
});

test('also resolve a fork PR when pull_requests is omitted', async () => {
  assert.deepEqual((await destination({run: {pull_requests: undefined}, listed: [pullRequest]})).output, preview);
});

test('refresh a linked PR before selecting its destination', async () => {
  const result = await destination({
    run: {pull_requests: [pullRequest]}, fetched: {43184: pullRequest},
  });
  assert.deepEqual(result.output, preview);
  assert.deepEqual(result.calls, [['get', {owner: 'sagemath', repo: 'sage', pull_number: 43184}]]);
});

for (const linked of [true, false]) {
  test(`skip a superseded PR head (${linked ? 'linked' : 'fork lookup'})`, async () => {
    const changed = {...pullRequest, head: {...pullRequest.head, sha: 'newer-commit'}};
    const result = await destination({
      run: {pull_requests: linked ? [pullRequest] : []},
      fetched: linked ? {43184: changed} : {}, listed: [changed],
    });
    assert.deepEqual(result.output, {});
    assert.match(result.notices[0], /PR is closed or its head has changed/);
  });
}

test('skip a linked PR that has closed since its documentation build', async () => {
  const result = await destination({
    run: {pull_requests: [pullRequest]}, fetched: {43184: {...pullRequest, state: 'closed'}},
  });
  assert.deepEqual(result.output, {});
  assert.match(result.notices[0], /PR is closed or its head has changed/);
});

test('an unresolved PR fails instead of publishing to doc-develop', async () => {
  await assert.rejects(destination(), /Cannot identify a unique open PR/);
});

test('an ambiguous PR fails instead of choosing an arbitrary destination', async () => {
  await assert.rejects(destination({listed: [pullRequest, {...pullRequest, number: 43185}]}),
    /Cannot identify a unique open PR/);
});

for (const [name, candidate] of [
  ['another base repository', {...pullRequest, base: {repo: {id: 1}}}],
  ['another fork', {...pullRequest, head: {...pullRequest.head, repo: {id: 1}}}],
  ['a deleted fork', {...pullRequest, head: {...pullRequest.head, repo: null}}],
  ['another branch', {...pullRequest, head: {...pullRequest.head, ref: 'other'}}],
  ['an invalid PR number', {...pullRequest, number: '43184; echo unexpected'}],
]) {
  test(`reject ${name}`, async () => {
    await assert.rejects(destination({listed: [candidate]}), /Cannot identify a unique open PR/);
  });
}

for (const field of ['head_repository', 'head_branch', 'head_sha']) {
  test(`reject missing ${field} in a PR run`, async () => {
    await assert.rejects(destination({run: {[field]: null}}), /incomplete PR head metadata/);
  });
}

test('publish an upstream develop push without a PR comment destination', async () => {
  const result = await destination({run: {
    event: 'push', head_repository: repository, head_branch: 'develop',
  }});
  assert.deepEqual(result.output, {alias: 'doc-develop'});
  assert.deepEqual(result.calls, []);
});

for (const [name, run] of [
  ['release tag', {event: 'push', head_repository: repository, head_branch: '11.0.beta8'}],
  ['unrelated branch', {event: 'push', head_repository: repository, head_branch: 'topic'}],
  ['fork develop branch', {event: 'push', head_branch: 'develop'}],
  ['manual run', {event: 'workflow_dispatch'}],
  ['merge queue', {event: 'merge_group'}],
]) {
  test(`do not publish ${name} as doc-develop`, async () => {
    const result = await destination({run});
    assert.deepEqual(result.output, {});
    assert.deepEqual(result.calls, []);
  });
}
