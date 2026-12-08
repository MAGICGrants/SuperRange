package zkp;

import commitment.Commiter;
import config.CommiterConfig;

public abstract class PedersenZKP extends ZKP {

	/**
	 * 
	 */
	private static final long serialVersionUID = 1L;

	protected final Commiter commiter = CommiterConfig.getInstance().getCommiter();
}
