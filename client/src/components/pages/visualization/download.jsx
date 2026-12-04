import { useEffect, useState } from 'react';
import { Button } from 'react-bootstrap';
import { saveAs } from 'file-saver';
import { LoadingOverlay } from '@/components/controls/loading-overlay/loading-overlay';
import { useSelector, useDispatch } from 'react-redux';
import { actions } from '@/services/store/modal';

export default function Download({ state }) {
  const dispatch = useDispatch();
  const visualization = useSelector((store) => store.visualization);
  const { source, id } = state;
  const { study, cancer, strategy } = visualization.publicForm;
  const [results, setResults] = useState(null);
  const [resultsError, setResultsError] = useState('');
  const [resultsAttempt, setResultsAttempt] = useState(0);
  const [downloading, setDownloading] = useState([]);
  const [downloadingPublic, setDownloadingPublic] = useState(false);
  const [downloadingWorkspace, setWorkspace] = useState(false);
  const mergeError = (message) =>
    dispatch(actions.mergeModal({ error: { visible: true, message } }));

  useEffect(() => {
    if (source !== 'user' || !id) return;
    const controller = new AbortController();
    setResults(null);
    setResultsError('');
    fetch('api/getResults', {
      method: 'POST',
      headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify({ id }),
      signal: controller.signal,
    })
      .then((response) => {
        if (!response.ok) {
          throw new Error(
            `Results are not available (HTTP ${response.status}).`
          );
        }
        return response.json();
      })
      .then(setResults)
      .catch((error) => {
        if (error.name !== 'AbortError') setResultsError(error.message);
      });
    return () => controller.abort();
  }, [source, id, resultsAttempt]);

  async function downloadOutput(file) {
    setDownloading((current) => [...current, file]);
    try {
      const query = new URLSearchParams({ id, file });
      const response = await fetch(`api/visualization/download?${query}`);
      if (!response.ok) throw new Error(`${file} is not available.`);
      saveAs(await response.blob(), file.split('/').pop());
    } catch (error) {
      mergeError(error.message || 'The download failed.');
    } finally {
      setDownloading((current) => current.filter((item) => item !== file));
    }
  }

  async function downloadPublic() {
    setDownloadingPublic(true);
    try {
      const response = await fetch('api/visualization/downloadPublic', {
        method: 'POST',
        headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({
          args: {
            study: study.value,
            cancerType: cancer.value,
            experimentalStrategy: strategy.value,
          },
        }),
      });
      if (!response.ok) throw new Error('Public data is not available.');
      saveAs(
        await response.blob(),
        `msigportal-${study.value}-${cancer.value}-${strategy.value}.tar.gz`
      );
    } catch (error) {
      mergeError(error.message || 'The public data download failed.');
    } finally {
      setDownloadingPublic(false);
    }
  }

  async function downloadWorkspace() {
    setWorkspace(true);
    try {
      const { mutationalProfiles, userForm, ...rest } = visualization;
      const response = await fetch('api/downloadWorkspace', {
        method: 'POST',
        headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({
          id: source === 'user' ? id : undefined,
          snapshot: true,
          state: {
            visualization: {
              ...rest,
              userForm: { ...userForm, email: '' },
              main: {
                ...rest.main,
                id: id || '',
                displayTab: 'profilerSummary',
              },
            },
          },
        }),
      });
      if (!response.ok) throw new Error('The snapshot is not available.');
      saveAs(await response.blob(), 'visualization-snapshot.zip');
    } catch (error) {
      mergeError(error.message || 'The snapshot download failed.');
    } finally {
      setWorkspace(false);
    }
  }

  return (
    <div className="bg-white border rounded p-4">
      {source === 'user' ? (
        <>
          {resultsError ? (
            <div role="alert">
              <p>{resultsError}</p>
              <Button
                variant="link"
                onClick={() => setResultsAttempt((attempt) => attempt + 1)}
              >
                Retry
              </Button>
            </div>
          ) : !results ? (
            <p>Loading files...</p>
          ) : (
            <>
              {results.statistics && (
                <p style={{ whiteSpace: 'pre-wrap' }}>{results.statistics}</p>
              )}
              {results.downloads.length ? (
                results.downloads.map((file) => (
                  <div key={file}>
                    <Button
                      variant="link"
                      disabled={downloading.includes(file)}
                      onClick={() => downloadOutput(file)}
                    >
                      <LoadingOverlay active={downloading.includes(file)} />
                      Download {file.split('/').pop()}
                    </Button>
                  </div>
                ))
              ) : (
                <p>No files available</p>
              )}
            </>
          )}
        </>
      ) : (
        <Button
          variant="link"
          disabled={downloadingPublic}
          onClick={downloadPublic}
        >
          <LoadingOverlay active={downloadingPublic} />
          Download matrices for selected study
        </Button>
      )}
      <Button
        variant="link"
        disabled={downloadingWorkspace}
        onClick={downloadWorkspace}
      >
        <LoadingOverlay active={downloadingWorkspace} />
        Download Snapshot
      </Button>
    </div>
  );
}
