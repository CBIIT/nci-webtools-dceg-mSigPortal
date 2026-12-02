import { Suspense, useCallback, useMemo, useState } from 'react';
import {
  Alert,
  Button,
  Col,
  Container,
  Form,
  Nav,
  Row,
  Tab,
} from 'react-bootstrap';
import Select from 'react-select';
import { useDispatch, useSelector } from 'react-redux';
import { useRecoilValue } from 'recoil';
import { actions } from '@/services/store/visualization';
import {
  useExposureOptionsQuery,
  useSeqmatrixOptionsQuery,
} from '@/services/store/rootApi';
import Loader from '@/components/controls/loader/loader';
import ErrorBoundary from '@/components/controls/errorBoundary/error-boundary';
import D3TreeLeaf from './treeLeafPlot';
import TreeLeafForm, { getCancerTypeOptions } from './treeLeafForm';
import { exportSvg, groupBy, getPlotTitle } from './treeLeaf.utils';
import {
  graphDataSelector,
  getInitialFormState,
  SIGNATURE_SET_NAME,
  PROFILE,
  MATRIX,
} from './treeLeaf.state';

// the server lays out the tree with radius plotSize / 2 (TREE_LEAF_RADIUS)
const plotSize = 2000;
const DEFAULT_STUDY = 'PCAWG';
const DEFAULT_STRATEGY = 'WGS';

export default function TreeAndLeaf({ state = {}, ...props }) {
  const publicForm = useSelector((store) => store.visualization.publicForm);
  const isUser = state.source === 'user';

  if (isUser) {
    return <TreeLeafTabs key={`user:${state.id ?? ''}`} state={state} />;
  }

  const resetKey = `public:${publicForm?.study?.value ?? ''}:${
    publicForm?.cancer?.value ?? ''
  }`;

  return (
    <TreeLeafView
      key={resetKey}
      state={state}
      isUser={false}
      publicSelection={publicForm}
      plotId="treeLeafPlot"
      allowSelect
      {...props}
    />
  );
}

function TreeLeafTabs({ state }) {
  const [display, setDisplay] = useState('user');

  return (
    <Tab.Container
      transition={false}
      activeKey={display}
      onSelect={(tab) => setDisplay(tab)}
    >
      <Nav variant="tabs">
        <Nav.Item>
          <Nav.Link
            eventKey="user"
            as="button"
            className="outline-none visualization"
          >
            <strong>User</strong>
          </Nav.Link>
        </Nav.Item>
        <Nav.Item>
          <Nav.Link
            eventKey="public"
            as="button"
            className="outline-none visualization"
          >
            <strong>Compare to Public Data</strong>
          </Nav.Link>
        </Nav.Item>
      </Nav>
      <Tab.Content className="bg-white tab-pane-bordered rounded-0 d-block">
        <Tab.Pane eventKey="user" className="border-0">
          <TreeLeafView
            state={state}
            isUser
            plotId="treeLeafPlot"
            allowSelect
          />
        </Tab.Pane>
        <Tab.Pane eventKey="public" className="border-0" mountOnEnter>
          <TreeLeafPublicCompare state={state} />
        </Tab.Pane>
      </Tab.Content>
    </Tab.Container>
  );
}

function uniqueOptions(values) {
  return [...new Set(values)]
    .sort((a, b) => a.localeCompare(b, undefined, { numeric: true }))
    .map((value) => ({ label: value, value }));
}

function TreeLeafPublicCompare({ state }) {
  const exposureQuery = useExposureOptionsQuery({});
  const seqmatrixQuery = useSeqmatrixOptionsQuery({
    columns: ['study', 'strategy', 'cancer'],
    profile: PROFILE,
    matrix: MATRIX,
  });
  const isLoading = exposureQuery.isLoading || seqmatrixQuery.isLoading;
  const error = exposureQuery.error || seqmatrixQuery.error;
  const [selection, setSelection] = useState({
    study: null,
    strategy: null,
    cancer: null,
  });

  // tree and leaf needs both SBS96 exposure and SBS96 seqmatrix data
  const sbs96Options = useMemo(() => {
    const key = (e) => `${e.study}|${e.strategy}|${e.cancer}`;
    const seqmatrixKeys = new Set((seqmatrixQuery.data || []).map(key));
    return (exposureQuery.data || []).filter(
      (e) =>
        e.signatureSetName?.endsWith(`${PROFILE}${MATRIX}`) &&
        seqmatrixKeys.has(key(e))
    );
  }, [exposureQuery.data, seqmatrixQuery.data]);
  const studyOptions = useMemo(
    () => uniqueOptions(sbs96Options.map((e) => e.study)),
    [sbs96Options]
  );
  const study =
    selection.study ??
    studyOptions.find((e) => e.value === DEFAULT_STUDY) ??
    studyOptions[0];

  const strategyOptions = useMemo(
    () =>
      uniqueOptions(
        sbs96Options
          .filter((e) => e.study === study?.value)
          .map((e) => e.strategy)
      ),
    [sbs96Options, study]
  );
  const preferredStrategy = selection.strategy?.value ?? DEFAULT_STRATEGY;
  const strategy =
    strategyOptions.find((e) => e.value === preferredStrategy) ??
    strategyOptions[0];

  const cancers = useMemo(
    () =>
      uniqueOptions(
        sbs96Options
          .filter(
            (e) => e.study === study?.value && e.strategy === strategy?.value
          )
          .map((e) => e.cancer)
      ),
    [sbs96Options, study, strategy]
  );
  const cancerTypes = useMemo(() => getCancerTypeOptions(cancers), [cancers]);
  const cancer =
    cancerTypes.find((e) => e.value === selection.cancer?.value) ??
    cancerTypes[0];

  if (isLoading) return <Loader message="Loading Public Data Options" />;
  if (error || !studyOptions.length) {
    return (
      <Alert variant="warning" className="m-3">
        Public SBS96 signature activity and mutational spectrum data is
        unavailable.
      </Alert>
    );
  }

  return (
    <>
      <Form className="p-3">
        <Row>
          <Col md="auto">
            <Form.Group controlId="treeLeafPublicStudy">
              <Form.Label>Study</Form.Label>
              <Select
                inputId="treeLeafPublicStudy"
                value={study}
                options={studyOptions}
                onChange={(e) =>
                  setSelection((prev) => ({ ...prev, study: e, cancer: null }))
                }
                aria-label="Public Study Selector"
              />
            </Form.Group>
          </Col>
          <Col md="auto">
            <Form.Group controlId="treeLeafPublicStrategy">
              <Form.Label>Experimental Strategy</Form.Label>
              <Select
                inputId="treeLeafPublicStrategy"
                value={strategy}
                options={strategyOptions}
                onChange={(e) =>
                  setSelection((prev) => ({
                    ...prev,
                    strategy: e,
                    cancer: null,
                  }))
                }
                aria-label="Public Experimental Strategy Selector"
              />
            </Form.Group>
          </Col>
          <Col md="auto">
            <Form.Group controlId="treeLeafPublicCancer">
              <Form.Label>Cancer Type</Form.Label>
              <Select
                inputId="treeLeafPublicCancer"
                value={cancer}
                options={cancerTypes}
                onChange={(e) =>
                  setSelection((prev) => ({ ...prev, cancer: e }))
                }
                aria-label="Public Cancer Type Selector"
              />
            </Form.Group>
          </Col>
        </Row>
      </Form>
      <TreeLeafView
        key={`compare:${study?.value}:${strategy?.value}`}
        state={state}
        isUser={false}
        publicSelection={{ study, strategy, cancers }}
        cancer={cancer?.value ?? ''}
        plotId="treeLeafPlotPublic"
        combineUserId={state.id}
        allowSelect
      />
    </>
  );
}

function TreeLeafView({
  state,
  isUser,
  publicSelection,
  plotId,
  allowSelect = false,
  cancer,
  combineUserId,
  ...props
}) {
  const dispatch = useDispatch();
  const combined = Boolean(combineUserId);
  const [form, setForm] = useState(() =>
    getInitialFormState({ isUser, publicSelection, combined })
  );

  const mergeForm = useCallback(
    (next) => setForm((prev) => ({ ...prev, ...next })),
    []
  );

  function handleExport() {
    const plotSelector = `#${plotId}`;
    const studyLabel = isUser
      ? 'User Data'
      : `${publicSelection?.study?.label}${combined ? ' + User Data' : ''}`;
    const fileName = `treeLeafPlot ${studyLabel} ${form.color.label}.svg`;
    exportSvg(plotSelector, fileName);
  }

  const handleSelect = useCallback(
    (event) => {
      // public samples are not in the user session
      if (combined && event?.Source !== 'User') return;
      dispatch(
        actions.mergeVisualization({
          main: {
            displayTab: 'mutationalProfiles',
            openSidebar: false,
          },
          mutationalProfiles: {
            sample: event.SampleName ?? event.Sample,
            filter: event.Filter ?? '',
          },
        })
      );
    },
    [dispatch, combined]
  );

  const defaultFallback = isUser
    ? 'The selected user session does not provide SBS96 mutation seqmatrix data.'
    : 'The selected study does not provide exposure and mutation seqmatrix data.';

  return (
    <Container
      fluid
      className="bg-white border rounded p-3 text-center"
      style={{ minHeight: 500 }}
      {...props}
    >
      <ErrorBoundary
        key={cancer ?? ''}
        fallback={(error) => (
          <Alert variant="warning">{error?.message || defaultFallback}</Alert>
        )}
      >
        <Suspense fallback={<Loader message="Loading Plot Data" />}>
          <TreeLeafContent
            state={state}
            isUser={isUser}
            publicSelection={publicSelection}
            plotId={plotId}
            combineUserId={combineUserId}
            form={cancer === undefined ? form : { ...form, cancer }}
            showCancer={!isUser && cancer === undefined}
            onChange={mergeForm}
            onExport={handleExport}
            onSelect={allowSelect ? handleSelect : undefined}
          />
        </Suspense>
      </ErrorBoundary>
    </Container>
  );
}

function TreeLeafContent({
  state,
  isUser,
  publicSelection,
  plotId,
  combineUserId,
  form,
  showCancer,
  onChange,
  onExport,
  onSelect,
}) {
  const { id: sessionId } = state;
  const combined = Boolean(combineUserId);
  const study = publicSelection?.study?.value ?? DEFAULT_STUDY;
  const strategy = publicSelection?.strategy?.value ?? DEFAULT_STRATEGY;

  const params = isUser
    ? { userId: sessionId, source: 'user', profile: PROFILE, matrix: MATRIX }
    : {
        study,
        strategy,
        signatureSetName: SIGNATURE_SET_NAME,
        profile: PROFILE,
        matrix: MATRIX,
        cancer: form.cancer,
        ...(combined && { userId: combineUserId, combine: true }),
      };

  const graphData = useRecoilValue(graphDataSelector(params));
  const { nodes, links, attributes, params: parameters } = graphData || {};
  const attributesBySample = useMemo(
    () => (attributes ? groupBy(attributes, 'Sample') : null),
    [attributes]
  );
  // nodes/links arrive already laid out by the server; just pass them through
  const layout = useMemo(
    () => (nodes && links ? { nodes, links } : null),
    [nodes, links]
  );

  if (graphData?.error) {
    throw new Error(graphData.error);
  }
  // Trigger ErrorBoundary when the request fails or returns no data
  if (graphData === null && !(isUser && !sessionId)) {
    throw new Error(
      isUser
        ? 'Failed to load Tree and Leaf data for this user session.'
        : 'Failed to load Tree and Leaf data for the selected study.'
    );
  }

  const plotTitle = getPlotTitle({
    isUser,
    combined,
    form,
    studyLabel: publicSelection?.study?.label,
    signatureSetName: parameters?.signatureSetName,
  });

  return (
    <>
      <div className="d-flex justify-content-between align-items-end">
        <TreeLeafForm
          isUser={isUser}
          combined={combined}
          form={form}
          onChange={onChange}
          attributes={attributes}
          cancers={publicSelection?.cancers}
          showCancer={showCancer}
        />
        <Button variant="link" onClick={onExport}>
          Export Plot
        </Button>
      </div>
      <div className="border rounded p-3 position-relative">
        <D3TreeLeaf
          id={plotId}
          width={plotSize}
          height={plotSize}
          onSelect={onSelect}
          layout={parameters ? layout : null}
          attributes={attributesBySample}
          form={form}
          plotTitle={plotTitle}
        />
      </div>
    </>
  );
}
